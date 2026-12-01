# Test design for the domain-sweep paper, taken from MsSpec_GRMES (written 2026-12-01)

Source: `MsSpec_GRMES/manuscript/ARTICLE_DESIGN.md` (sections 2 and 4) and `PROTOCOL.md` (section 5).
Reference is always dense LU from the same build and session. All methods use `vibrational_damping='averaged_tl'`
(SE gives NaN with `debye_waller` from order 2: FAILURE_LOG F-013).

## Questions (same order as GRMES)

| Q | Question for the sweep | Set |
|---|---|---|
| Q1 | How close is sweep k to LU (global ε, Pendry R, worst direction) across many materials? | P100 |
| Q2 | How does the error fall with sweep order, and how does it relate to ρ(M)? | P100, orders 1..8 on a subset (like GRMES E3) |
| Q4 | Time and memory against cluster size | Cu size series (GRMES E8), big set B01-B04 |
| Q5 | Comparison with SE orders 1-3 | P100 series arms |
| Q6 | Failures: count, reason, worst cases shown | all runs |
| Q7 | Beyond LU memory | big set (GRMES B01-B06, 262-277 atoms) |

## Sets

| Set | Cases | Source | State |
|---|---|---|---|
| P100 | 50 high (ρ ≥ 1.2) + 50 low (ρ < 1), 12-149 atoms, from prod3000 | `MsSpec_GRMES/runs/p100/rows.csv` | 2-case test done (H01, L01) |
| big | B01-B06, 262-277 atoms | `MsSpec_GRMES/runs/big/rows.csv` | not run |
| E8 Cu size | Cu hemispheres 3-7 planes, 300 eV | GRMES E8 | not run |
| E10 energy | 3 materials × 6 energies 50-800 eV | GRMES E10 | not run |

Runner: `run_sets.py` (pool runner `run_pool_timed.py` unchanged, damping switch). Plots: `plots/make_plots.py` (F4 house style).
