#!/bin/sh
# Build libmsspec_sweep_gpu.so, the optional GPU back end of the domain sweep. Needs nvcc, cuBLAS, cuSOLVER,
# OpenBLAS and LAPACK. The Fortran modules of MsSpec do not link to CUDA; they load this library at run time.
# NVCC and CUDA_ARCH can be set in the environment (default arch: the GPU of this machine).
set -e
cd "$(dirname "$0")"
${NVCC:-nvcc} -O3 -std=c++17 -arch=${CUDA_ARCH:-native} -shared -Xcompiler -fPIC,-fopenmp \
    ms_sweep_gpu.cu ms_sweep_cpu64.cpp -o libmsspec_sweep_gpu.so -lcublas -lcusolver -lopenblas -llapack -lgomp
echo "built $(pwd)/libmsspec_sweep_gpu.so"
