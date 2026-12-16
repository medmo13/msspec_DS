# Outward Domain-Sweep Block Gauss--Seidel

Partitioning the cluster radially into subdomains $\Omega_1, \dots, \Omega_K$ ordered away from the emitter allows exact dense LU factorisation of strong short-range intradomain scattering $\mathbf{M}_{kk} = \mathbf{I} - \mathbf{G}_{kk}\mathbf{T}_k$, coupled iteratively across domains by relaxed block Gauss--Seidel sweeps with weight `sweep_beta`.

## Mixed-Precision Row Storage (`sweep_precision`)

| `sweep_precision` | Format | Bytes / Element | Device |
|---|---|---|---|
| `'single'` | Complex FP32 | 8 | CPU or GPU |
| `'tf32'` | Complex FP32 (`TF32` product) | 8 | GPU |
| `'fp16'` | Complex FP16 (column-block scaled) | 4 | GPU |
| `'bf16'` | Complex BF16 | 4 | GPU |
| `'double'` | Complex FP64 | 16 | CPU |

Under `'single'`, `'tf32'`, `'fp16'`, and `'bf16'`, diagonal domain factors, solution vectors, and residuals remain in FP32 while `sweep_cache_mib` caps stored row memory.
