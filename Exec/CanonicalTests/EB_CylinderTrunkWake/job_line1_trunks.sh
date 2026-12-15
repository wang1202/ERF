#!/bin/bash
#SBATCH --account=YOUR_NERSC_ACCOUNT_g
#SBATCH --qos=regular
#SBATCH --constraint=gpu
#SBATCH --nodes=16
#SBATCH --ntasks-per-node=4
#SBATCH --gpus-per-node=4
#SBATCH --cpus-per-task=32
#SBATCH --gpu-bind=none
#SBATCH --time=12:00:00
#SBATCH --job-name=erf_canopy_L1
#SBATCH --output=erf_canopy_L1_%j.out
#SBATCH --error=erf_canopy_L1_%j.err

# ==============================================================================
# Line 1 (Trunks Only Heated in Stage B [30, 58 s], OFF in Stage C [58, 86 s])
# Branches automatically from the completed Stage A checkpoint in $PSCRATCH/ERF_Canopy_StageA
# ==============================================================================
set -euo pipefail

export LMOD_PAGER=none PAGER=cat
module unload darshan cray-netcdf cray-hdf5 cray-parallel-netcdf cray-netcdf-hdf5parallel cray-hdf5-parallel 2>/dev/null || true
module load PrgEnv-gnu gpu cray-mpich cray-libsci

export MPICH_GPU_SUPPORT_ENABLED=1
export MPICH_OFI_NIC_POLICY=GPU
export SLURM_CPU_BIND="cores"

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
if [[ -x "${SUBMIT_DIR}/MyBuild/Exec/erf_exec" ]]; then
    ERF_HOME="${SUBMIT_DIR}"
elif [[ -x "${SUBMIT_DIR}/../Exec/erf_exec" ]]; then
    ERF_HOME="$(cd "${SUBMIT_DIR}/../.." && pwd)"
elif [[ -x "${SUBMIT_DIR}/../../../MyBuild/Exec/erf_exec" ]]; then
    ERF_HOME="$(cd "${SUBMIT_DIR}/../../.." && pwd)"
else
    echo "ERROR: Set ERF_HOME=/path/to/ERF before running sbatch."
    exit 1
fi

ERF_EXEC="${ERF_EXEC:-${ERF_HOME}/MyBuild/Exec/erf_exec}"
CASE_DIR="${ERF_HOME}/Exec/CanonicalTests/EB_CylinderTrunkWake"
STAGEA_DIR="${STAGEA_DIR:-${PSCRATCH}/ERF_Canopy_StageA}"
LINE_MODE="${LINE_MODE:-line1}"

if [[ "${LINE_MODE}" == "line2" ]]; then
    INPUT_DECK="${INPUT_DECK:-${CASE_DIR}/inputs_line2_both}"
    RUN_DIR="${RUN_DIR:-${PSCRATCH}/ERF_Canopy_Line2_Both}"
else
    INPUT_DECK="${INPUT_DECK:-${CASE_DIR}/inputs_line1_trunks}"
    RUN_DIR="${RUN_DIR:-${PSCRATCH}/ERF_Canopy_Line1_Trunks}"
fi

mkdir -p "${RUN_DIR}"
cp -f "${ERF_EXEC}" "${RUN_DIR}/erf_exec"
cp -f "${INPUT_DECK}" "${RUN_DIR}/inputs"
cp -f "${CASE_DIR}/analyze_trunk_wake_spectra.py" "${RUN_DIR}/"

# On first launch of this branch, seed checkpoint + probe logs from Stage A!
if ! ls -1d "${RUN_DIR}"/chk[0-9]* >/dev/null 2>&1; then
    STGA_CHK=""
    for d in $(ls -1d "${STAGEA_DIR}"/chk[0-9]* 2>/dev/null | sort -V || true); do
        if [[ -s "${d}/Header" && -s "${d}/job_info" && -s "${d}/Level_0/BaseState_H" ]]; then
            STGA_CHK="${d}"
        fi
    done
    if [[ -z "${STGA_CHK}" ]]; then
        echo "ERROR: No completed Stage A checkpoint found in ${STAGEA_DIR}."
        exit 1
    fi
    CHK_BASE="$(basename "${STGA_CHK}")"
    echo "Seeding ${RUN_DIR} from Stage A checkpoint ${STGA_CHK}..."
    ln -s "${STGA_CHK}" "${RUN_DIR}/${CHK_BASE}"
    cp -f "${STAGEA_DIR}"/probe_*.log "${RUN_DIR}/"
fi

# Delegate restart check, probe trimming, and srun launch to Stage A runner logic
RUN_DIR="${RUN_DIR}" INPUT_DECK="${RUN_DIR}/inputs" ERF_HOME="${ERF_HOME}" \
    bash "${ERF_HOME}/MyBuild/EB_CylinderTrunkWake/job_stageA_spinup.sh"
