# Normal-equation ("always convergent") series: results on real MsSpec kernels

Method: expand `(A^H A) x = A^H b`, `A = I - K`, instead of `(I-K)^-1 = sum K^n`.
Landweber step `alpha = 1/sigma_max^2` has `rho = 1 - 1/kappa^2 < 1` for any invertible `A`;
Chebyshev weighting of the same series has `rho = (kappa-1)/(kappa+1)`. One order = one `A` pass plus one `A^H` pass.
Code: `always_convergent_series.py` (4 unit tests pass), `benchmark_always_convergent.py`, `export_divergent_kernels.py`.
Raw numbers: `always_convergent_results.csv` (last run: the four divergent kernels only), plot `always_convergent_convergence.png`.
RHS = 9 unit absorber columns; error is relative to a dense LU solve; 60 orders.

| Material | n | rho(K) | best affine rho (omega scan, full spectrum) | kappa(A) | Landweber rho | Chebyshev rate | orders to 1e-2 / 1e-3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| GaAs | 343 | 0.372 | 0.284 | 6.4 | 0.9757 | 0.724 | 16 / 23 |
| Ti | 686 | 0.811 | 0.518 | 8.8 | 0.9870 | 0.791 | 22 / 31 |
| Mg | 1631 | 0.504 | 0.474 | 7.9 | 0.9839 | 0.770 | 20 / 28 |
| ZnO | 1804 | 0.740 | 0.537 | 11.2 | 0.9920 | 0.833 | 28 / 40 |
| MgO | 773 | 0.869 | 0.811 | 13.5 | 0.9945 | 0.859 | 33 / 48 |
| **Au** | 686 | **1.103** | 0.634 | 12.2 | 0.9932 | 0.845 | 30 / 44 |
| **Pt** | 686 | **1.157** | 0.656 | 14.9 | 0.9955 | 0.871 | 36 / 53 |
| **AlN** | 1527 | **1.028** | 0.671 | 18.8 | 0.9972 | 0.897 | 47 / not in 60 |
| Ir | 1400 | 0.511 | 0.485 | 14.3 | 0.9951 | 0.867 | 35 / 51 |

## Findings

1. **The guarantee holds on real data.** All nine kernels, including the three with rho(K) > 1, give a convergent
   series, and Chebyshev reaches the LU solution (error 1e-4 to 2e-3 at order 60).
2. **It is not rho << 1.** Plain Landweber has rho 0.976 to 0.997 (it never reached 1e-2 error within 60 orders:
   10% to 57% remaining). Chebyshev rates are 0.72 to 0.90, set entirely by kappa(I - G0 T) = 6 to 19.
   That is a property of the physics, not of the expansion.
3. **On these kernels it loses to the existing affine renormalization.** With the full spectrum known, the best
   affine omega already gives rho 0.63 to 0.67 on the three rho(K) > 1 cases, versus 0.85 to 0.90 for Chebyshev
   (which also costs two passes per order). The affine route is worse only in that it needs the whole spectrum
   (dense EIG) to pick omega, and `IDEA_AUDIT.md` shows sampled or fixed omega failing the 10% pointwise gate.
   So the new series's real advantage is that it needs no omega and no eigenvalues, not a smaller rho.
4. **Block-Jacobi preconditioning does nothing here.** The diagonal atom blocks of K are exactly zero (checked
   on Au), so P = I and kappa is unchanged. A useful preconditioner has to include inter-atom coupling
   (nearest-neighbour shells or a sweep), as the earlier proxy study tried.
5. **Limits of this test.** The three divergent kernels are only mildly divergent (1.03 to 1.16). Sigma_min and
   sigma_max were estimated with Lanczos, so the quoted kappa and rates are estimates. No PED observable was
   computed, only the solution columns. LU timings in the CSV include warm-up and should not be compared with
   iteration times. Chebyshev needs a lower bound on sigma_min; an underestimate degrades the rate.

## Conclusion and what would make it useful

The reformulation delivers "rho < 1 always" exactly, as a theorem, but the achievable rate is bounded by
kappa(A), which here is 6 to 19. To get rho << 1 the operator must be preconditioned so that kappa(PA) is
close to 1. Candidates, in order of promise: (a) a short-range exact inverse over the nearest-neighbour cluster
around each atom, (b) a Gauss-Seidel/triangular sweep ordered by distance, (c) GMRES, which gets the same
optimal-polynomial benefit without the squared condition number of the normal equation.
Recommended next step: test (a)/(b) as `P` inside this same framework on the Au/Pt/AlN kernels (the kernel
export has no atom-block metadata beyond block size, so atom positions must be exported too).

---

# Update: Gauss-Seidel sweep series with a certificate

Code: `sweep_series`, `certified_series`, `block_sweep_operators` in `always_convergent_series.py` (7 tests pass);
benchmark `benchmark_sweep.py` -> `sweep_results.csv`. Kernels and cluster files come from
`export_divergent_kernels.py` (per-atom block sizes sum to n on all four kernels, so the atom order is verified).

**Series.** Order the atoms and write A = I - K = L - U, where L is the block lower triangle (diagonal blocks are the
identity because K has no self-propagation). The series is x_{m+1} = x_m + L^-1 (b - A x_m). Each order updates every
atom with the already-updated waves of the atoms before it. The coefficients are fixed, so this is a true series.

Orders needed to reach a given relative error against LU (9 absorber columns). "Affine" uses the best omega from the full
spectrum, which is an oracle that needs the dense eigenvalue solve. The sweep needs no omega and no eigenvalues.

| Material | rho(K) | sweep rho (file order) | sweep 1e-2 / 1e-3 | affine 1e-2 / 1e-3 | normal-eq Chebyshev 1e-2 / 1e-3 |
|---|---:|---:|---:|---:|---:|
| Au | 1.103 | 0.517 | 5 / 8 | 9 / 13 | 30 / 44 |
| Pt | 1.157 | 0.527 | 5 / 9 | 9 / 14 | 36 / 53 |
| AlN | 1.028 | 0.583 | 7 / 11 | 11 / 16 | 47 / 68 |
| Ir | 0.511 | 0.232 | 4 / 5 | 7 / 9 | 35 / 51 |

Findings:
1. The sweep needs about 1.5 to 2 times fewer orders than oracle-tuned affine renormalization and about 6 to 9 times
   fewer than the guaranteed normal-equation series. The certificate kept the sweep on all four kernels.
2. Ordering by distance from the emitter does not help. rho(outward) = 0.575 (Au), 0.580 (Pt), 0.676 (AlN), 0.222 (Ir),
   versus file order 0.517 / 0.527 / 0.583 / 0.232 and random orders 0.49 to 0.70. Outward and inward sweeps give the
   same rho, which is consistent with reciprocity of the kernel.
3. Grouping nearest neighbours (exact inverse inside a group, sweep across groups) lowered rho further on the
   14-atom clusters (g=7: Au 0.20, Pt 0.21), but not monotonically for Ir.
4. **There is still no proof that the sweep converges.** Measured rho < 1 on 9 kernels and about 200 random orders, but
   the iteration matrix is not a norm contraction (||M||_2 = 1.7 to 3.2), and a random dense test kernel with rho(K) ~ 1.6
   made the sweep diverge. Hence `certified_series`: it monitors the residual over a window of 4 orders and restarts with
   the guaranteed normal-equation series if the residual does not contract. This gives a guaranteed result, but the
   fast rate is only guaranteed when the check passes.
5. Cost per order. The prototype computes A x and the triangular solve separately (two n^2 operations). A production sweep
   updates atom by atom and needs one pass, the same as one Watson order.

Not done: PED observables, clusters above 42 atoms, grouped sweep on AlN, and a Fortran implementation.

---

# Round 2: numerical-range step, deflation, SOR/SSOR

Code: `numerical_range_step`, `richardson_series`, `sweep_system`, `deflated_series`, `sor_sweep_series` in
`always_convergent_series.py` (12 tests pass). Benchmark `benchmark_improvements.py` -> `improvements_results.csv`.
Matrix level only (9 absorber columns vs LU); no PED observables. Entries are orders to reach error 1e-2 / 1e-3.
"none" = did not converge, or no proven step exists.

| Method | Au | Pt | AlN | Ir |
|---|---|---|---|---|
| sweep (reference) | 5 / 8 | 5 / 9 | 7 / 11 | 4 / 5 |
| Watson series, no deflation | diverges | diverges | diverges | 7 / 10 |
| Watson series, deflate 8 modes | 8 / 13 | 9 / 15 | 23 / 42 | 6 / 9 |
| sweep, deflate 1 mode | 4 / 7 | 5 / 8 | 7 / 10 | 4 / 5 |
| sweep, deflate 4 modes | 4 / 6 | 5 / 7 | 6 / 9 | 4 / 5 |
| sweep, deflate 8 modes | 4 / 6 | 5 / 7 | 6 / 9 | 4 / 5 |
| SOR, best omega (0.9; 1.0 for Ir) | 4 / 6 | 4 / 7 | 5 / 8 | 4 / 5 |
| SSOR, best omega (2 passes per order) | 3 / 4 | 3 / 5 | 4 / 6 | 3 / 4 |
| numerical-range step on A, or on the sweep operator | none | none | none | none |

1. Numerical-range step (convergent-Born-series analogue): 0 lies inside W(A) and inside W of the sweep operator for all
   four kernels, so no proven step exists. Absorption is not strong enough here.
2. Deflation makes the divergent Watson series converge (rho(K) 1.03 to 1.16 -> 0.66, 0.68, 0.91 after 8 modes), but the
   result is worse than the plain sweep, and AlN needs 42 orders because many eigenvalues are close to the edge.
   On the sweep it lowers rho (Au 0.52 -> 0.36 with 4 modes) and saves about 2 orders. The cost of the Arnoldi matvecs
   is not counted here.
3. SOR with omega = 0.9 saves about 25% of the orders at no extra cost per order. SSOR needs fewer orders but 2 passes
   each: 8 / 10 / 12 / 8 passes for 1e-3, versus 8 / 9 / 11 / 5 for the plain sweep, so it gives no gain per pass.

---

# Real MsSpec PED test of the sweep series

Fortran change: `MS_SWEEP_SERIES` in `msspec_python3/src/msspec/spec/fortran/phd_mi_noso_nosp_nosym/axb_mat_ms_la.f`
(backup: `axb_mat_ms_la.f.orig_before_sweep`). Enabled by `MSSPEC_TEST_SWEEP_SERIES=1`, with `MSSPEC_SWEEP_ORDER`,
`MSSPEC_SWEEP_OMEGA` and `MSSPEC_SWEEP_VERBOSE`. It replaces the LU solve (`ZGETRF`/`ZGETRS`) of the dense `I - G0T`
system by an in-place block SOR sweep (one pass per order); the TAU storage and PED code are unchanged.
Runner: `ped_sweep_test.py` (uses the `<Material>_inversion.py` scripts of `msspec_algo/test_materials_lowKE`).
Observable: `cross_section` of the theta scan (141 angles) vs the LU result of the same build.
Entries: PED relative-L2 error / maximum pointwise error (floor = 1e-3 of the maximum).

| Order | Au (rho 1.10) | Pt (rho 1.16) | AlN (rho 1.03) | Ir (rho 0.51) |
|---:|---|---|---|---|
| 2 | 13.4% / 44% | 24.4% / 57% | 19.6% / 46% | 2.4% / 10.8% |
| 3 | 4.3% / 13% | 5.6% / 22% | 7.9% / 16% | 1.3% / 7.0% |
| 4 | 1.6% / 7.1% | 3.0% / 21% | 3.8% / 12% | 0.14% / 0.33% |
| 5 | 0.72% / 2.7% | 1.4% / 8.4% | 2.1% / 6.1% | 0.04% / 0.19% |
| 6 | 0.27% / 0.8% | 0.49% / 2.5% | 1.5% / 4.5% | 0.008% / 0.04% |
| 8 | 0.07% / 0.2% | 0.13% / 0.5% | 0.53% / 1.3% | 0.001% / 0.00% |

Au with omega = 0.9: order 4 gives 1.7% / 3.6%, order 5 gives 0.50% / 1.4%.

Limits: clusters of 14 to 37 atoms; one energy per material; wall time is not comparable because the dense `I - G0T`
matrix is still built (the benefit would come from avoiding the factorization and from a matrix-free pass).
The pointwise error for a 10% gate is first met at order 5 (Au, Pt, AlN) and at order 3 (Ir).

---

# Round 3: the outward domain sweep (2 orders on all 8 cases)

## What changed

The series is the same kind (a multiplicative block sweep, one operator pass per order), with two changes:

1. **Order: sweep outward from the emitter.** Earlier I judged ordering from the spectral radius, which is identical for a
   sweep and its reverse (reciprocity), so it looked irrelevant. The first few orders are a transient that depends on the
   source, which sits on the emitter. Matrix-level tests on 5 clusters (`order_study.py`): outward ordering is always
   best and inward always worst (GaAs-200, shells, error after 1 pass: 14% outward, 71% inward). "Up in z" is NOT a
   universal rule: it is best on the small clusters (emitter on top) and worst on GaAs-200 (emitter mid-cluster).
2. **Blocks: exact local solves on groups of atoms.** Groups of at most g atoms are solved exactly (one LU factor
   each, assembled once) and swept in outward order. Grouping uses geometry only: each group is seeded at the
   unassigned atom nearest to the emitter and grown by the atom with the largest sum of 1/r to its members
   (no matrix entries needed; coupling-norm grouping was only slightly better). Default g = min(32, max(8, (NAT+2)/3)).
   Overlapping patches were rejected: they cost k+1 passes per order. RRE, SOR above 1, SSOR and a symmetric
   up+down sweep did not help at equal passes.

Matrix-level result at 3 passes (solution error): Au 0.14%, Pt 0.19%, Ir 0.06%, AlN 1.6%, GaAs-200 0.47%.
Scripts: `benchmark_round3.py`, `order_study*.py`; data `round3_results.csv`.

## Fortran (real MsSpec PED)

`MS_SWEEP_GRP` in `phd_mi_noso_nosp_nosym/axb_mat_ms_la.f` (backups `axb_mat_ms_la.f.orig_before_*`), enabled by
`MSSPEC_TEST_SWEEP_SERIES=3` with `MSSPEC_SWEEP_ORDER`, `MSSPEC_SWEEP_GROUP_ATOMS` (0 = automatic). The streamed
action `MS_MATRIX_ACTION_BLOCK` now takes an atom mask (module `MS_SWEEP_MOD`) so that one group's rows cost only that
group's share of a pass. Local blocks come from `MS_TREE_PAIR_BLOCK`. Validation: with one group holding all atoms the
first order reproduces LU exactly (PED error 0.0000%, residual 2e-7); the earlier matrix-free sweep is unchanged (0.5017%).

Max pointwise / rel-L2 PED error vs LU (same build), by order:

| Case | order 1 | order 2 | order 3 | order 4 |
|---|---|---|---|---|
| Au (ρ 1.10) | 36% / 9.5% | 3.8% / 1.4% | 0.56% / 0.23% | 0.07% / 0.02% |
| Pt (ρ 1.16) | 34% / 11.6% | 5.3% / 1.4% | 0.5% / 0.21% | 0.1% / 0.03% |
| Ir (ρ 0.51) | 5.9% / 2.6% | 0.5% / 0.21% | 0.1% / 0.03% | 0.0% / 0.00% |
| AlN (ρ 1.03) | 24% / 11.0% | 7.7% / 2.7% | 2.3% / 0.56% | 0.5% / 0.18% |
| GaAs-200, 20 eV (ρ 1.27) | 21% / 8.4% | 4.3% / 2.3% | 1.2% / 0.55% | 0.2% / 0.07% |
| GaAs-200, 40 eV | 12% / 6.6% | 2.6% / 0.93% | 0.4% / 0.14% | 0.1% / 0.03% |
| GaAs-200, 70 eV | 25% / 11.1% | 3.6% / 1.7% | 0.8% / 0.25% | 0.1% / 0.05% |
| GaAs-200, 100 eV | 20% / 8.1% | 3.9% / 1.1% | 0.6% / 0.24% | 0.1% / 0.03% |

The 10% pointwise gate is met at order 2 on every case (order 1 on Ir). For comparison on GaAs-200 at order 3 the
existing I_REN runs give 56% (optimized omega, 20 eV) and 24 to 62% (fixed omega 0.7, 20 to 100 eV) rel-L2; the earlier
atom-by-atom sweep needed 5 to 6 orders for the same gate. Figure: `figures/fig3_round3.png`.

## Cost (GaAs-200, idle machine, single runs)

| | LU | outward domain sweep, order 2 | order 3 |
|---|---|---|---|
| 70 eV | 54 s, 2.9 GiB | 12.6 s, 0.62 GiB (cache off) | 14.7 s |
| 100 eV | 83 s, 4.4 GiB | 17.1 s, 0.87 GiB (cache off) | 18.9 s |

Local setup: for g = 32 the largest local system is 1152 unknowns (7 groups, 123 MiB of factors, about 2.5% of the flops
of one full LU factorization). `MSSPEC_TREE_GEOMETRY_CACHE=0` saves 190 to 230 MiB at no time cost. 16 threads gave no
speedup (the action is a small part of the run). Earlier timings at 20 and 40 eV in `ped_gaas200_grp_results.csv` were
disturbed by other jobs running at the same time; use the idle-machine rows above.

## Limits

- Convergence is measured, not proven; the Fortran has no residual fallback yet (it prints the residual only).
- The grouping assumes the absorber is atom 1 and uses `1/r` as the coupling proxy.
- Small clusters were tested at one energy each; GaAs-200 at four.
- The sweep still needs the exact local solve, so for the same group size the setup grows as m^3; g is the accuracy/setup knob.

## Round 4: residual safety fallback and 12-case PED test

Method: outward domain sweep, default order 2, true-residual check (tolerance 0.03), adaptive extra orders up to 12,
dense LU fallback on growth, stagnation or NaN. Data: `ped_cases_results.csv`, log `ped_cases.log`.
Error is the PED difference against LU from the same build (rel-L2 and max pointwise).

| Case | Adaptive: orders checked | rel-L2 | max pointwise | Fallback | RSS vs LU (MiB) |
|---|---|---|---|---|---|
| Bi200 20 eV | 2,3 | 0.016 | 0.050 | no | 425 vs 1548 |
| MoS2-200 20 eV | 2-5 | 0.008 | 0.026 | no | 369 vs 1231 |
| Si n150 50 eV | 2,3 | 0.004 | 0.012 | no | 374 vs 1056 |
| Si n150 30 eV | 2-4 | 0.004 | 0.012 | no | 292 vs 667 |
| MgO n40 10 eV | 2,3 | 0.032 | 0.093 | no | 174 vs 184 |
| MgO n80 40 eV | 2-4 | 0.009 | 0.025 | no | 232 vs 345 |
| Fe n40 30 eV | 2,3 | 0.009 | 0.014 | no | 185 vs 221 |
| MgO n120 20 eV | 2-4 | 0.016 | 0.091 | no | 241 vs 411 |
| Fe n150 50 eV | 2-4 | 0.008 | 0.025 | no | 437 vs 1343 |
| MgO n80 10 eV | 2-4 | 0.015 | 0.061 | no | 192 vs 227 |
| GaAs n40 20 eV | 2 | 0.005 | 0.012 | no | 183 vs 206 |
| MgO n150 30 eV | 2-6 | 0.009 | 0.046 | no | 282 vs 630 |

Result: all 12 cases pass the 10% pointwise gate with the adaptive default and no fallback was needed.
Fixed order 2 passes the gate on 4 of 12 cases only (Si 50 eV, Si 30 eV, Fe 30 eV, GaAs n40, and Bi200 at 10.5% just misses).
Fixed order 1 passes on 1 of 12 (GaAs n40). So "3 orders or fewer" holds for 5 of 12 cases (Bi200, Si 50 eV, MgO n40, Fe n40, GaAs n40);
the other 7 need 4 to 6 orders (MgO n150 30 eV needs 6). The residual check is what makes this safe.
Time is not always lower than LU on small clusters (adaptive extra orders cost one operator pass each).

## Round 5: fixed orders 1-5 on the 12 clusters

Data: `ped_cases_results.csv` (orders 1, 2, adaptive), `ped_orders_results.csv` (orders 3-5), runner `ped_cases_orders.py`,
figures `figures/fig4_12clusters.png`, `figures/fig5_orders_needed.png` (script `make_figures_all.py`). Max pointwise error vs LU (%):

| Case | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Bi200 20 eV | 30.5 | 10.5 | 5.0 | 1.6 | 0.5 |
| MoS2-200 20 eV | 83.4 | 23.5 | 14.9 | 6.6 | 2.6 |
| Si n150 50 eV | 24.3 | 5.9 | 1.2 | 0.2 | 0.0 |
| Si n150 30 eV | 37.8 | 9.1 | 3.3 | 1.2 | 0.7 |
| MgO n40 10 eV | 75.6 | 28.9 | 9.3 | 3.7 | 1.6 |
| MgO n80 40 eV | 119.6 | 48.9 | 9.7 | 2.5 | 1.1 |
| Fe n40 30 eV | 52.5 | 8.4 | 1.4 | 0.3 | 0.0 |
| MgO n120 20 eV | 72.4 | 42.7 | 12.4 | 9.1 | 2.7 |
| Fe n150 50 eV | 71.7 | 15.8 | 3.4 | 2.5 | 0.4 |
| MgO n80 10 eV | 198.7 | 36.6 | 14.8 | 6.1 | 2.0 |
| GaAs n40 20 eV | 6.5 | 1.2 | 0.1 | 0.0 | 0.0 |
| MgO n150 30 eV | 498.0 | 79.4 | 44.0 | 15.3 | 7.1 |

Orders needed for the 10% gate (fixed order): 1 on GaAs n40; 2 on Si 50, Si 30, Fe 30; 3 on Bi200, MgO n40, MgO n80 40 eV, Fe n150;
4 on MoS2, MgO n120, MgO n80 10 eV; 5 on MgO n150. Passing at order 3: 8 of 12 (not 5 as the adaptive default suggested, because
the adaptive default asks for one more order than needed on 7 cases). All 12 pass at order 5. MgO is the slow family: its error falls
about 2 to 3 times per order, against 4 to 8 times on GaAs-200.

## Round 6: all methods on 19 clusters (material, energy, size, emitter depth, rotation)

Script `benchmark_methods.py` (data `methods_benchmark.csv`, runs `methods_runs/`, figure `figures/fig6_methods_benchmark.png`).
Reference: LU of the same build. OMP_NUM_THREADS=4 for every run; BO search paused; another session's job used about 3 of 20 cores,
so times are indicative. Methods: Watson series order 3, I_REN G_n order 3 (omega 0.7, not tuned), atom sweep order 6 (matrix-free),
domain sweep fixed order 2 and 3, domain sweep adaptive default (residual check, LU fallback), streamed GMRES (rtol 1e-3).
Cases: Cu planes 3-6 at 40 eV; Au planes 4 at 15, 40, 80 eV; Cu planes 5 with emitter plane 1, 2, 3 and rotation 0, 20, 45 degrees;
MgO, Si, Fe, GaAs, Al, Ag; and two hard kernels found by the BO search (Ir 8.2 eV planes 6, rho 3.0; Cu3Au-L12 5.3 eV planes 6, rho 2.46).

Findings:
1. Watson series and I_REN order 3 are useless on all 19 cases (31% to 3e5% error). The atom sweep is good on easy cases but fails on
   MgO (1562%), Al (33%), Ag (18%), Ir and Cu3Au (more than 4000%). GMRES is exact (error under 0.001%) when it runs.
2. Domain sweep order 3 is under 5% on 16 of 19 cases (best 0.02%); order 2 is under 10% on 11 of 19. It fails at fixed order on
   MgO planes 4 (28% at order 3), Ir (640%) and Cu3Au (38%).
3. Adaptive default: correct on all 19. MgO converged by itself (3.0%, more orders). On Ir and Cu3Au the residual stayed near 0.8 after
   3 orders, the sweep stopped as not converged and fell back to dense LU (exact result, no saving, 1.1x to 1.5x the LU time).
4. Orientation and emitter depth made no real difference (Cu 83-98 atoms: 0.2 to 0.7% at order 3 for emitter plane 1, 2, 3 and rotation 0, 20, 45).
5. Memory: domain sweep uses 0.28 to 0.9 of the LU memory (Cu 183 atoms: 414 vs 1454 MiB); series and atom sweep use 0.15 to 0.8.
   Time: the domain sweep is faster than LU on large clusters (Cu 183 atoms: 10.8 s vs 51 s at order 3) and about equal on small ones.
   GMRES is 1 to 4.5 times slower than LU on these sizes.
6. Streamed GMRES crashed (heap corruption, "free(): invalid next size") on 7 of 19 cases (Au 80 eV, MgO, Si, Fe, Al, Ir, Cu3Au).
   I have not yet checked whether my edits to MS_MATRIX_ACTION_BLOCK cause it.
