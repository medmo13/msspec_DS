# Build Instructions

Consult `msspec_standard/BUILD.md` for Python setup, then compile:

=== "Standard CPU Sweep"

    ```bash
    cd msspec_standard/msspec_python3/src/msspec/phagen/fortran && make all BUILDDIR=$PWD/build
    cd ../../spec/fortran && make all BUILDDIR=$PWD/build
    ```

=== "CUDA / Stored-Row Backend"

    ```bash
    sh msspec_standard/msspec_python3/src/msspec/spec/fortran/phd_mi_noso_nosp_nosym/gpu/build.sh
    ```

*(The external backend requires CUDA toolkit, `cuBLAS`, `cuSOLVER`, OpenBLAS, and LAPACK.)*
