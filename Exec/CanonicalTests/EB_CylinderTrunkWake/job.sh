#!/bin/bash
#SBATCH --account=YOUR_NERSC_ACCOUNT_g
#SBATCH --qos=regular
#SBATCH --constraint=gpu
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --cpus-per-task=32
#SBATCH --gpu-bind=none
#SBATCH --time=06:00:00
#SBATCH --job-name=erf_trunk_wake
#SBATCH --output=erf_trunk_wake_%j.out
#SBATCH --error=erf_trunk_wake_%j.err

# ==============================================================================
# NERSC Perlmutter GPU Slurm Script — ERF Cylinder Trunk-Wake Single-Level DNS
#
# Before submitting:
#   1. Replace YOUR_NERSC_ACCOUNT_g above with your Perlmutter GPU project
#      (e.g., m1657_g or your DOE/ARM allocation ending in _g).
#   2. Build ERF once in ERF/MyBuild on a login node:
#        mkdir -p MyBuild && cd MyBuild
#        bash ../Exec/CanonicalTests/EB_CylinderTrunkWake/build_perlmutter.sh
#   3. Submit from ERF/, ERF/MyBuild/, or CASE_DIR (stages into $PSCRATCH automatically):
#        sbatch ../Exec/CanonicalTests/EB_CylinderTrunkWake/job.sh
# ==============================================================================

set -euo pipefail

export LMOD_PAGER=none PAGER=cat
module unload darshan cray-netcdf cray-hdf5 cray-parallel-netcdf cray-netcdf-hdf5parallel cray-hdf5-parallel 2>/dev/null || true
module load PrgEnv-gnu
module load gpu
module load cray-mpich cray-libsci

# GPU-aware Cray MPICH + Slingshot NIC pinning
export MPICH_GPU_SUPPORT_ENABLED=1
export MPICH_OFI_NIC_POLICY=GPU
export SLURM_CPU_BIND="cores"

# Locate ERF root whether submitted from ERF/, ERF/MyBuild/, or CASE_DIR
SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
if [[ -z "${ERF_HOME:-}" ]]; then
    if [[ -x "${SUBMIT_DIR}/MyBuild/Exec/erf_exec" ]]; then
        ERF_HOME="${SUBMIT_DIR}"
    elif [[ -x "${SUBMIT_DIR}/../Exec/erf_exec" ]]; then
        ERF_HOME="$(cd "${SUBMIT_DIR}/../.." && pwd)"
    elif [[ -x "${SUBMIT_DIR}/Exec/erf_exec" && -d "${SUBMIT_DIR}/../Exec/CanonicalTests/EB_CylinderTrunkWake" ]]; then
        ERF_HOME="$(cd "${SUBMIT_DIR}/.." && pwd)"
    elif [[ -x "${SUBMIT_DIR}/../../../MyBuild/Exec/erf_exec" ]]; then
        ERF_HOME="$(cd "${SUBMIT_DIR}/../../.." && pwd)"
    else
        echo "ERROR: Could not find MyBuild/Exec/erf_exec. Build in ERF/MyBuild first or set ERF_HOME=/path/to/ERF."
        exit 1
    fi
fi

ERF_EXEC="${ERF_EXEC:-${ERF_HOME}/MyBuild/Exec/erf_exec}"
CASE_DIR="${ERF_HOME}/Exec/CanonicalTests/EB_CylinderTrunkWake"
INPUT_DECK="${INPUT_DECK:-${CASE_DIR}/inputs}"

# Stage to $PSCRATCH for high-bandwidth Lustre I/O (100-Hz probe logs + checkpoints)
RUN_DIR="${RUN_DIR:-${PSCRATCH}/ERF_CylinderTrunkWake}"
mkdir -p "${RUN_DIR}"
cp -f "${ERF_EXEC}" "${RUN_DIR}/erf_exec"
cp -f "${INPUT_DECK}" "${RUN_DIR}/inputs"
cp -f "${CASE_DIR}/analyze_trunk_wake_spectra.py" "${RUN_DIR}/"

cd "${RUN_DIR}"
echo "Running in: ${RUN_DIR}"
echo "Executable: ${RUN_DIR}/erf_exec"
echo "Nodes: ${SLURM_JOB_NUM_NODES}, MPI ranks: $(( SLURM_JOB_NUM_NODES * 4 ))"

# Detect expected finest level from inputs (0 for single-level DNS)
EXPECTED_MAX_LEV="$(awk -F= '/^[[:space:]]*amr\.max_level[[:space:]]*=/{gsub(/[^0-9]/,"",$2); print $2}' inputs | tail -n 1)"
EXPECTED_MAX_LEV="${EXPECTED_MAX_LEV:-0}"

# Automatically resume from latest complete, level-compatible checkpoint (version-sorted for >99,999 steps)
RESTART_ARG=""
LATEST_CHK=""
for d in $(ls -1d chk[0-9]* 2>/dev/null | sort -V || true); do
    if [[ "${d}" =~ ^chk[0-9]+$ && -s "${d}/Header" && -s "${d}/job_info" && -s "${d}/Level_${EXPECTED_MAX_LEV}/BaseState_H" ]]; then
        CHK_LEV="$(sed -n '2p' "${d}/Header" | tr -d '[:space:]')"
        if [[ "${CHK_LEV}" == "${EXPECTED_MAX_LEV}" ]]; then
            LATEST_CHK="${d}"
        else
            echo "ERROR: Found checkpoint ${d} with finest_level=${CHK_LEV}, expected ${EXPECTED_MAX_LEV}. Archive old checkpoints before running."
            exit 1
        fi
    fi
done
if [[ -n "${LATEST_CHK}" ]]; then
    echo "Found existing complete checkpoint ${LATEST_CHK} -- checking restart time and trimming probe logs..."
    rc=0
    python3 - "${LATEST_CHK}/Header" inputs << 'PYEOF' || rc=$?
import glob, math, os, re, sys

hdr_path, inp_path = sys.argv[1], sys.argv[2]
with open(hdr_path, "r") as f:
    hlines = [l.strip() for l in f if l.strip()]
dt0 = float(hlines[7].split()[0])
t0  = float(hlines[8].split()[0])

stop_time = 100.0
sample_per = 0.01
with open(inp_path, "r") as f:
    for line in f:
        s = line.split("#", 1)[0].strip()
        m_stop = re.match(r"^stop_time\s*=\s*([0-9.eE+-]+)", s)
        if m_stop:
            stop_time = float(m_stop.group(1))
        m_sper = re.match(r"^erf\.sample_point_per\s*=\s*([0-9.eE+-]+)", s)
        if m_sper:
            sample_per = float(m_sper.group(1))

if t0 >= stop_time - 1.0e-5:
    print(f"Checkpoint time t={t0:.6f} s already reached stop_time={stop_time:.6f} s; skipping run.")
    sys.exit(42)

# Match ERF::is_it_time_for_action: if InitData() on restart will re-emit t0, drop >= t0; else drop > t0
re_emits_t0 = (t0 > 0.0) and (math.floor(t0 / sample_per) != math.floor((t0 - dt0) / sample_per))
cutoff = (t0 - 1.0e-9) if re_emits_t0 else (t0 + 1.0e-9)

trimmed_files = 0
dropped_rows = 0
for pfile in sorted(glob.glob("probe_*.log")):
    with open(pfile, "r") as pf:
        lines = pf.readlines()
    kept = []
    dropped = 0
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            kept.append(line)
            continue
        try:
            tval = float(s.split()[0])
        except ValueError:
            kept.append(line)
            continue
        if tval <= cutoff:
            kept.append(line)
        else:
            dropped += 1
    if dropped > 0:
        tmp = pfile + ".tmp"
        with open(tmp, "w") as pf:
            pf.writelines(kept)
        os.replace(tmp, pfile)
        trimmed_files += 1
        dropped_rows += dropped

print(f"Resuming at t={t0:.6f} s (dt0={dt0:.6e} s, re_emits_t0={re_emits_t0}): trimmed {dropped_rows} post-checkpoint rows across {trimmed_files} probe logs.")
PYEOF
    if [[ "${rc}" -eq 42 ]]; then
        echo "Simulation already complete at ${LATEST_CHK} -- running spectral analysis and exiting cleanly."
        python3 analyze_trunk_wake_spectra.py --run-dir . || true
        exit 0
    elif [[ "${rc}" -ne 0 ]]; then
        exit "${rc}"
    fi
    RESTART_ARG="amr.restart=${LATEST_CHK}"
fi

NTASKS=$(( SLURM_JOB_NUM_NODES * 4 ))

# Bind 1 MPI rank per A100 GPU with reversed Perlmutter PCIe/NIC affinity (3 - LOCALID)
srun -n "${NTASKS}" --ntasks-per-node=4 --cpus-per-task=32 --cpu-bind=cores \
    bash -c "
      export CUDA_VISIBLE_DEVICES=\$((3 - SLURM_LOCALID))
      exec ./erf_exec inputs amrex.use_gpu_aware_mpi=1 ${RESTART_ARG}
    "

echo "Simulation finished at $(date)"
