<p align="center"><img src="assets/msspec_DS_banner.svg" alt="MsSpec Domain Sweep" width="100%"/></p>

# MsSpec Domain Sweep (`msspec_DS`)

Adds `algorithm='domain_sweep'` to `MsSpec`: clusters are partitioned outward from the emitter into subdomains inverted by local LU factorisation and coupled through relaxed block Gauss--Seidel passes.

## Modified `MsSpec` Modules

Relative to `msspec_standard/msspec_python3/src/msspec/`:

| File | Role |
|---|---|
| `parameters.py`, `calculator.py` | Exposes `domain_sweep` and `sweep_*` parameters |
| `spec/fortran/common_sub/ms_sweep_groups.f` | Subdomain partitioning |
| `spec/fortran/phd_mi_noso_nosp_nosym/axb_mat_ms_la.f` | Domain-sweep block Gauss--Seidel solver |
| `spec/fortran/phd_mi_noso_nosp_nosym/ms_sweep_ext.f` | External CPU/GPU backend bridge |
| `spec/fortran/phd_mi_noso_nosp_nosym/gpu/` | GPU and stored-row CPU backends |
| `spec/fortran/eig/common/eig_sweep_matrix.f` | Sweep iteration-matrix eigenvalue diagnostic |
