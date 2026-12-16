<p align="center">
  <img src="docs/assets/msspec_DS_banner.svg" alt="MSSPEC DS" width="100%"/>
</p>

<p align="center">
[![Documentation](https://img.shields.io/badge/Docs-MkDocs_Material-indigo?logo=materialformkdocs)](https://medmo13.github.io/msspec_DS/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25308795.svg)](https://doi.org/10.5281/zenodo.25308795)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](license.txt)
[![CUDA + CPU](https://img.shields.io/badge/Backends-CPU%20%7C%20CPU__Stored%20%7C%20GPU-76B900?logo=nvidia)](docs/usage.md)
[![Precision](https://img.shields.io/badge/Precision-FP64%20%7C%20FP32%20%7C%20TF32%20%7C%20FP16%20%7C%20BF16-teal)](docs/methods.md)
</p>

<p align="center"><strong>[Documentation Site](https://medmo13.github.io/msspec_DS/) · [GitHub Wiki](https://github.com/medmo13/msspec_DS/wiki) · [Installation](#installation) · [Quickstart](#quickstart) · [Verification](#verification) · [Citation](#citation)</strong></p>

---

## Overview

`msspec_DS` extends the `MsSpec` multiple-scattering package with an outward-ordered **domain-sweep** solver (`algorithm='domain_sweep'`) for photoelectron diffraction (`PED`).

The atomic cluster is partitioned into contiguous radial domains ordered outward from the photoemitter. Each subdomain is inverted exactly via local LU factorisation, while inter-domain coupling is resolved iteratively through relaxed block Gauss--Seidel sweeps across CPU, main-memory row-cached (`'cpu_stored'`), and CUDA GPU (`'gpu'`) backends in FP64, FP32, TF32, FP16, or BF16 storage.

## Key Capabilities

| Parameter / Option | Values | Purpose |
|---|---|---|
| `sweep_order` / `sweep_beta` | `int` (default `3`), `float` (default `0.8`) | Number of relaxed block Gauss--Seidel sweeps and relaxation weight |
| `sweep_group_atoms` / `sweep_overlap` | `int` (`0` = auto), shared boundary atoms | Controls subdomain size and Schwarz-style overlap |
| `sweep_device` | `'cpu'`, `'cpu_stored'`, `'gpu'` | On-the-fly CPU evaluation, RAM row caching, or GPU row storage |
| `sweep_precision` | `'auto'`, `'double'`, `'single'`, `'tf32'`, `'fp16'`, `'bf16'` | Controls off-diagonal row storage precision (`'auto'` uses FP32 on GPU, FP64 on `'cpu_stored'`) |
| `sweep_cache_mib` | `int` (`-1` unbounded, `0` uncached) | Bounds host/GPU cached row memory |

## Installation

See `msspec_standard/BUILD.md` for Python prerequisites, then compile the `phagen` and `spec` extensions:

```bash
cd msspec_standard/msspec_python3/src/msspec/phagen/fortran && make all BUILDDIR=$PWD/build
cd msspec_standard/msspec_python3/src/msspec/spec/fortran && make all BUILDDIR=$PWD/build

# Optional CUDA / cuBLAS / cuSOLVER stored-row backend:
sh msspec_standard/msspec_python3/src/msspec/spec/fortran/phd_mi_noso_nosp_nosym/gpu/build.sh
```

## Quickstart

```python
from msspec.calculator import MSSPEC

calc = MSSPEC(spectroscopy="PED", algorithm="domain_sweep")
calc.calculation_parameters.sweep_order = 6        # sweeps (default 3)
calc.calculation_parameters.sweep_beta = 0.8       # relaxation weight
calc.calculation_parameters.sweep_group_atoms = 0  # atoms per domain (0 = auto)
calc.calculation_parameters.sweep_overlap = 0      # shared overlap atoms
calc.calculation_parameters.sweep_adaptive = False
```

## Verification & Study Scripts

Study tables and scripts reside in `diverse_pool_50/`, `article/study/` (60-case study, overlap options, and `gpu_sweep/`), and `grmes_sets/`. Local path placeholders starting with `external/` (`P3000`, `LOWKE`, `GR`, `FIXED_SE`) can be pointed to local `MsSpec` cluster directories before re-running full sweeps.

## Documentation

- **[Documentation Site](https://medmo13.github.io/msspec_DS/)** — Algorithm details, parameter reference, and backend build instructions
- **[GitHub Wiki](https://github.com/medmo13/msspec_DS/wiki)** — Quick-reference guide

## Citation

```bibtex
@software{benaissa_msspec_ds,
  author  = {Benaissa, Mohammed},
  title   = {{msspec\_DS}: domain sweep for photoelectron diffraction in MsSpec},
  version = {1.0.0},
  doi     = {10.5281/zenodo.25308795},
  url     = {https://github.com/medmo13/msspec_DS},
  license = {GPL-3.0-or-later}
}
```

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`), derived from `MsSpec` (`https://msspec.cnrs.fr`). See [license.txt](license.txt).
