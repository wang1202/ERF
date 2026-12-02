#!/bin/bash
# ==============================================================================
# Build ERF (CUDA + GPU-Aware MPI) on NERSC Perlmutter
# Usage:
#   cd /path/to/ERF
#   bash Exec/CanonicalTests/EB_CylinderTrunkWake/build_perlmutter.sh
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ERF_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"

echo "=== Initializing AMReX submodule if needed ==="
cd "${ERF_ROOT}"
git submodule update --init --recursive Submodules/AMReX

echo "=== Loading NERSC Perlmutter environment ==="
module load PrgEnv-gnu
module load gpu
module load cmake cray-mpich cray-libsci

export MPICH_GPU_SUPPORT_ENABLED=1

BUILD_DIR="${ERF_ROOT}/build_perlmutter"
mkdir -p "${BUILD_DIR}"
cd "${BUILD_DIR}"

# Clean Cray compiler wrapper link flags for CUDA nvcc host-link compatibility
CRAY_LIBS_CLEAN=$(CC --cray-print-opts=libs | sed 's/-Wl,--as-needed,//g; s/,--no-as-needed//g; s/,-l/ -l/g')

cmake -DCMAKE_BUILD_TYPE:STRING=Release \
      -DCMAKE_C_COMPILER=cc \
      -DCMAKE_CXX_COMPILER=CC \
      -DCMAKE_CUDA_ARCHITECTURES=80 \
      -DERF_DIM:STRING=3 \
      -DERF_PRECISION:STRING=DOUBLE \
      -DERF_ENABLE_MPI:BOOL=ON \
      -DERF_ENABLE_CUDA:BOOL=ON \
      -DERF_USE_INTERNAL_AMREX:BOOL=ON \
      -DERF_ENABLE_NETCDF:BOOL=OFF \
      -DERF_ENABLE_TESTS:BOOL=OFF \
      -DERF_ENABLE_DOCUMENTATION:BOOL=OFF \
      "${ERF_ROOT}"

make -j 16 erf_exec

echo ""
echo "=================================================================="
echo "Build complete! Executable:"
ls -lh "${BUILD_DIR}/Exec/erf_exec"
echo "=================================================================="
