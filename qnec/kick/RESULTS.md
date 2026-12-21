# Interacting QNEC kick test: interim (following the pre-registered plan, referee/plan_interacting_qnec/REPORT.md)
**State.** Vacuum kicked by U = exp(-i eps sum_b f_b h_b), with a Gaussian bond profile of width w and eps = 1. In the continuum CFT this saturates the 1+1D QNEC (R = 1). The right-mover is swept by a null-moving cut.

**Observables.**
- R = (S'' + 6S'^2)/(2 pi T_kk), median over the core (T > 0.5 Tmax).
- Three T_kk definitions: energy density e, energy current j/v, and mix = (e + j/v)/2.
- Single-site and two-site (even-only) differences.

**Pre-registered claims.** Only whether, and how fast, R -> 1 as w grows, and whether that rate depends on Delta. No violation claims, no gravity reading, no novelty claim.

## Step 1: exact free control on a ring (free_kick.py, control*.py)
| w | ring 802: R(e) / R(j) / R(mix) | ring 1602: R(e) / R(j) / R(mix) |
|---|---|---|
| 4 | 0.911 / 0.960 / 0.934 | |
| 8 | 0.981 / 0.992 / 0.986 | 0.979 / 0.991 / 0.985 |
| 12 | 0.993 / 0.999 / 0.996 | 0.990 / 0.996 / 0.993 |
| 16 | 1.001 / 1.004 / 1.002 | 0.996 / 0.999 / 0.997 |
| 24 | 1.013 / 1.014 / 1.013 | 1.001 / 1.003 / 1.002 |
| 32 | | 1.005 / 1.006 / 1.006 |

- R approaches 1 as w grows, as predicted.
- An overshoot appears at large w/N and shrinks about 10x when N doubles (w = 24: +0.013 -> +0.001). That makes it a finite-ring effect, not lattice physics. The clean approach to 1 holds for w/N <~ 0.01. Larger rings are needed to fit the rate.
- Even-only differences are systematically lower at small w (for example 0.925 at w = 8).
- Bug found and fixed on the way: the far endpoint of the region was contaminated by the left-mover at N = 802; the energy-current sign was corrected.

## Step 2: open chain, TeNPy (tebd_kick.py), N = 120, w = 6, chi = 48
- **Exact free reference, same geometry** (free_open.py; energy filtered with [1/4, 1/2, 1/4] to remove the open-chain 2k_F ripple): R = 0.784 / 0.817 / 0.800 (single-site) and 0.854 / 0.875 / 0.864 (two-site).
- **Validation passed.** TeNPy at Delta = 0 gives 0.8540 / 0.8745 / 0.8638 (two-site), against the exact 0.8543 / 0.8747 / 0.8640. That holds both with the fine time steps and with the faster ones used below (0.8542 / 0.8742 / 0.8638). Single-site agreement is about 1%. The truncation error (1e-6) is above the referee's 1e-10 target; chi = 48 is saturated.

**First interacting points (w = 6 only)**

| Delta | R(e) / R(j) / R(mix), single-site | two-site |
|---|---|---|
| -0.5 | 1.364 / 1.385 / 1.374 | 1.368 / 1.396 / 1.382 |
| 0 | 0.794 / 0.829 / 0.811 | 0.854 / 0.874 / 0.864 |
| +0.5 | 0.328 / 0.365 / 0.346 | 0.626 / 0.618 / 0.634 |

- R depends strongly on the interaction at w = 6: above 1 for attraction, well below 1 for repulsion.
- Delta = +0.5 shifts by a factor of 2 between difference steps, so it is not reliable.
- Single width only. The pre-registered claim (the trend in w) is NOT yet answered.

## Needed next
- Widths 8-16 on longer chains (N >= 200) with chi >= 96 and truncation error <= 1e-10.
- Check of the velocity sensitivity (v +- 1%).
- A larger free ring to fit the approach rate.
- A referee pass on these numbers.

Each TeNPy run at N = 120 takes about 10 minutes, so the full scan is several hours of compute.

# CORRECTION (2026-12-21, found by scheduled scan run A3)
All R values above from tebd_kick.py at Delta != 0 lack a factor v (the null cut moves one site per sample, so the bound is
2 pi e/v). Corrected two-site R(mix) = v * raw: w=6: 0.898 (Delta=-0.5), 0.864 (0), 0.824 (+0.5); w=8 (chi=64): 0.929 / 0.934 / 0.935.
The 'strong Delta dependence' reported above was this bug and is withdrawn. At w=8 the three Deltas agree within 0.006, which is below
the chi=64 accuracy (chi=64 fails the pre-registered 10% check at Delta=0; see scan/NOTES.txt). Scan rerun at chi=128 / 192.
