# msspec_DS: domain sweep for photoelectron diffraction in MsSpec

A copy of the MsSpec multiple-scattering package with one more solver for
photoelectron diffraction (PED): `algorithm='domain_sweep'`. The cluster is cut
into domains ordered outward from the emitter. Each domain is solved by a local
LU factorisation, and relaxed block Gauss-Seidel passes couple the domains.

MsSpec is developed at the Institut de Physique de Rennes and is distributed
under the GPL (see `license.txt`). Upstream: https://msspec.cnrs.fr

## Use

```python
calc = MSSPEC(spectroscopy='PED', algorithm='domain_sweep')
calc.calculation_parameters.sweep_order = 6        # number of passes (default 3)
calc.calculation_parameters.sweep_beta = 0.8       # relaxation weight (default)
calc.calculation_parameters.sweep_group_atoms = 0  # atoms per domain, 0 = automatic
calc.calculation_parameters.sweep_overlap = 0      # shared atoms per domain
calc.calculation_parameters.sweep_adaptive = False # adaptive weight
```

Back ends of the sweep (the default is `cpu`):

| `sweep_device` | matrix rows | needs |
|---|---|---|
| `'cpu'` | rebuilt at each pass | the normal build |
| `'cpu_stored'` | kept in main memory | `gpu/build.sh` |
| `'gpu'` | kept in free GPU memory, the rest rebuilt | `gpu/build.sh`, NVIDIA GPU |

On the GPU the external back end works in FP32 or lower formats. On the CPU
(`'cpu_stored'`) it works in FP32 or in double precision. `sweep_precision` sets
the format:

| `sweep_precision` | stored rows | bytes per element | device |
|---|---|---|---|
| `'single'` | complex FP32 | 8 | CPU or GPU |
| `'tf32'` | complex FP32, TF32 tensor-core product | 8 | GPU |
| `'fp16'` | complex FP16, one scale per column block | 4 | GPU |
| `'bf16'` | complex BF16 | 4 | GPU |
| `'double'` | complex FP64 | 16 | CPU |

The default, `'auto'`, selects `'single'` on the GPU and `'double'` for
`'cpu_stored'`.

With the first four formats the factors, the solution and the residual stay in
FP32. `sweep_cache_mib` limits the memory for stored rows (`-1`: no limit,
`0`: no row is kept).

## Build

See `msspec_standard/BUILD.md` for the Python environment.

```bash
cd msspec_standard/msspec_python3/src/msspec/phagen/fortran && make all BUILDDIR=$PWD/build
```
```bash
cd msspec_standard/msspec_python3/src/msspec/spec/fortran && make all BUILDDIR=$PWD/build
```
Optional back end (CUDA toolkit, cuBLAS, cuSOLVER, OpenBLAS, LAPACK):
```bash
sh msspec_standard/msspec_python3/src/msspec/spec/fortran/phd_mi_noso_nosp_nosym/gpu/build.sh
```

The normal build compiles the domain-sweep solver without OpenMP: the operator
action of the `cpu` sweep runs on one thread.

## Main changes

Paths are relative to `msspec_standard/msspec_python3/src/msspec/`.

| File | Content |
|---|---|
| `parameters.py`, `calculator.py` | `domain_sweep` algorithm and `sweep_*` parameters |
| `spec/fortran/common_sub/ms_sweep_groups.f` | domains |
| `spec/fortran/phd_mi_noso_nosp_nosym/axb_mat_ms_la.f` | sweep solver |
| `spec/fortran/phd_mi_noso_nosp_nosym/ms_sweep_ext.f` | interface to the external back end |
| `spec/fortran/phd_mi_noso_nosp_nosym/gpu/` | GPU and stored-row CPU back end |
| `spec/fortran/eig/common/eig_sweep_matrix.f` | iteration matrix of the sweep (eigenvalues) |

## Study scripts

- `diverse_pool_50/`: sample pool, runs, spectra and plots
- `article/study/`: 60-case study, overlap options and back-end benchmark (`gpu_sweep/`)
- `grmes_sets/`: extra case selection

The CSV files hold the result tables. Run folders, scattering matrices and scans
are not in the repository.

### Inputs that are not in the repository

The study scripts read these from local folders. Their paths start with the
placeholder `external/`. Edit them before use.

| Name | Defined in | Content |
|---|---|---|
| `P3000` | `msspec_standard/material_platform/platform_common.py` | clusters and metadata of most cases |
| `LOWKE` | `diverse_pool_50/run_theta_scan.py` | scripts of the low-energy cases |
| `GR` | `grmes_sets/run_sets.py` | case list of the extra set |
| `FIXED_SE` | `article/study/run_study.py` | MsSpec tree used for the series-expansion runs |

The scripts expect the Python environment in `msspec_standard/_venv`.
