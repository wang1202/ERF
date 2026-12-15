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
#SBATCH --job-name=erf_canopy_L2
#SBATCH --output=erf_canopy_L2_%j.out
#SBATCH --error=erf_canopy_L2_%j.err

# ==============================================================================
# Line 2 (Trunks + Lower Surface Heated in Stage B [30, 58 s], OFF in Stage C [58, 86 s])
# Branches automatically from the completed Stage A checkpoint in $PSCRATCH/ERF_Canopy_StageA
# ==============================================================================
set -euo pipefail

SUBMIT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
if [[ -x "${SUBMIT_DIR}/job_line1_trunks.sh" ]]; then
    LINE_MODE="line2" exec bash "${SUBMIT_DIR}/job_line1_trunks.sh"
else
    ERF_HOME="${ERF_HOME:-$(cd "${SUBMIT_DIR}/../.." && pwd)}"
    LINE_MODE="line2" exec bash "${ERF_HOME}/MyBuild/EB_CylinderTrunkWake/job_line1_trunks.sh"
fi
