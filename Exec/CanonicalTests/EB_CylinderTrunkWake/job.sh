#!/bin/bash
#SBATCH --account=YOUR_NERSC_ACCOUNT_g
#SBATCH --qos=regular
#SBATCH --constraint=gpu
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --cpus-per-task=32
#SBATCH --gpu-bind=none
#SBATCH --time=06:00:00
#SBATCH --job-name=erf_trunk_wake
#SBATCH --output=erf_trunk_wake_%j.out
#SBATCH --error=erf_trunk_wake_%j.err

# ==============================================================================
# NERSC Perlmutter GPU Slurm Script — ERF Cylinder Trunk-Wake Spectral Proof
#
# Before submitting:
#   1. Replace YOUR_NERSC_ACCOUNT_g above with your Perlmutter GPU project
#      (e.g., m4106_g or your DOE/ARM allocation ending in _g).
#   2. Build ERF once in ERF/MyBuild on a login node:
#        mkdir -p MyBuild && cd MyBuild
#        bash ../Exec/CanonicalTests/EB_CylinderTrunkWake/build_perlmutter.sh
#   3. Submit from ERF/, ERF/MyBuild/, or CASE_DIR (stages into $PSCRATCH automatically):
#        sbatch ../Exec/CanonicalTests/EB_CylinderTrunkWake/job.sh
# ==============================================================================

set -euo pipefail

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
echo "Nodes: ${SLURM_JOB_NUM_NODES}, MPI ranks: ${SLURM_NTASKS}"

# Auto-detect latest checkpoint if resuming an unfinished run
RESTART_ARG=""
LATEST_CHK=$(ls -1d chk[0-9]* 2>/dev/null | sort | tail -n 1 || true)
if [[ -n "${LATEST_CHK}" ]]; then
    echo "Found existing checkpoint ${LATEST_CHK} -- resuming automatically!"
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
