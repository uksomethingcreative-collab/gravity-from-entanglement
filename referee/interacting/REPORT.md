# Referee report: interacting/ (Corner 3, XXZ chain)

Scope: interacting/xxz.py, ff_check.py, packet.py, precision_scan.py, their outputs, RESULTS.md.
Nothing outside referee/interacting/ was edited. Scripts and outputs here:

- `hp_check.py` – XXZ ground state in the Sz=0 sector, refined by mixed-precision iterative refinement (residual 1e-57 to 1e-88), rho_A and K_A = -log rho_A in mpmath (dps 60, checked at 90). Same packet, same beta, same energy density as packet.py. Usage `python hp_check.py N Delta l...`.
- `free_hp.py` – free-fermion control at N=400 in mpmath (no 1e-15 clip).
- `offsets_check.py` – sensitivity of the ratio to the lattice offsets in beta(x).
- Outputs: `hp_N14_output.txt`, `hp_N16_m06_output.txt`, `hp_N16_others_output.txt`, `hp_N18_m06_output.txt`, `free_hp_output.txt`, `offsets_output.txt`.

Validation: at Delta=0, hp_check.py reproduces the free-fermion correlation-matrix ratios exactly (N=12,14,16). Its double-precision floored columns reproduce precision_scan.py's N=16 table to 4 digits, so the codes agree and the difference below is purely precision.

## 1. Setup (OK)
- H = sum[(S+S- + h.c.)/2 + Delta SzSz] = SxSx + SySy + Delta SzSz; v = pi sqrt(1-Delta^2)/(2 arccos Delta) is the standard des Cloizeaux-Gaudin velocity for J=1 (v=1 at Delta=0, pi/2 at Delta=1). Same Eq. used in Giudici et al. (Eq. 28) and Mendes-Santos et al. (Eq. 27). Delta<0 is the attractive side in this sign convention. Correct.
- Jordan-Wigner c_j^dag = prod_{k<j}(-2Sz_k) S+_j: correct ((-1)^{n_k} string, up = occupied). Ground state confirmed in Sz=0 for all cases run.
- O|0> is not an eigen-excitation, and for Delta != 0 the "automatic projection onto empty modes" in the packet.py docstring no longer holds exactly. This does not matter: Tr((rho1-rho0)K_A) is linear in rho1, so if K_A = (2pi/v) sum beta h + const, equality holds for ANY state. The test is a test of the operator BW form on matrix elements selected by this state. It is NOT a first-law test (the change is O(1), dS != d<K>); RESULTS.md "Known" section calls it a first-law test – reword (minor).

## 2. beta(x) (OK, but offsets matter a lot at these sizes)
- Cardy-Tonni 1608.01283 Sec. 3.5 (Eq. 42, interval touching one boundary of a finite strip with equal boundary conditions), mapped to [0,L], gives exactly (L/pi)(cos(pi x/L) - cos(pi l/L))/sin(pi l/L), reducing to (l^2-x^2)/(2l) for L>>l. The repo's formula is right. Same structure as the open-chain BW forms in Giudici et al. Eq. 11.
- Offsets x=j+1, Leff=N+1, lA=l+1/2 are the natural free-fermion choice (sine modes). But sensitivity is large (offsets_output.txt): moving the cut by +-1/2 site changes the ratio by +-10-20% at l=6-8 and +-5% at l=20. So a +-3% agreement at l<=9 can be explained by an O(0.1)-site Delta-dependent shift of the effective wall/cut (interacting open XXZ has its own boundary length). **Medium:** agreement at the 2-4% level at these l is weak evidence. Only the trend with l is informative.
- Minor: de[l-1] includes half of the bond that straddles the cut (not an operator in A). beta there is about 1/2, so the effect is small, but it should be stated.

## 3. Precision (main finding, HIGH)
The floor scan is not a fair separator. On the near-pure modes d_i = <u_i|rho1|u_i> >= 0, so every floored value is a one-sided LOWER bound. Stability between floors does not mean convergence. High-precision results (ratio exact/local):

| Delta | N | l=5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| 0 | 16 | 1.024 | 1.020 | 1.020 | 1.022 | |
| +0.3 | 16 | 1.031 | 1.026 | 1.025 | 1.025 | |
| +0.6 | 16 | 1.038 | 1.033 | 1.030 | 1.029 | |
| -0.3 | 16 | 1.013 | 1.012 | 1.014 | 1.017 | |
| -0.6 | 16 | 0.970 | 0.975 | 0.982 | 0.995 | |
| -0.6 | 18 | 0.970 | 0.974 | 0.979 | 0.983 | 0.994 |

(N=16, Delta=-0.6 floored at 1e-14: 0.966, 0.959, 0.945, 0.927, matching RESULTS.md.)
- Delta=-0.6 is NOT 3-7% low and is not drifting away from 1. The true ratio is 0.97-0.99 and rises toward 1 with l. At fixed l it drifts down slowly with N (l=5: 0.989, 0.975, 0.972, 0.970, 0.970 for N=10-18), so the large-l limit is open.
- The "trusted" Delta=+0.3/+0.6 entries at l=7-8 in RESULTS.md (1.015-1.023) are also biased low by up to 1.5%.
- Up to 12% of Delta rho_A sits on modes with w < 1e-12 (minimum w down to 1e-50). The packet probes high entanglement energies, so double precision cannot do this. eigsh tol 1e-14 is not the issue: the double GS residual is already ~3e-15. It is that Schmidt values below about 1e-16 are not representable relative to O(1) ones.
- Free control: the l>=40 collapse is exactly the 1e-15 clip in free() (dK saturates at -ln(1e-15)=34.5). In mpmath (free_hp.py) the N=400 ratios are 1.016, 1.009, 1.0065, 1.0057, 1.0052 for l=10, 20, 40, 80, 160. The quoted l=20 value "1.002" was itself precision-contaminated (true 1.009). The control converges to about 1.005, not exactly 1. RESULTS.md should say this, not "1.002".

## 4. Literature (read: abstracts or PDF summaries via fetch, marked)
- Giudici, Mendes-Santos, Calabrese, Dalmonte, arXiv:1807.01322, PRB 98, 134403 (2018) [PDF read via summary]. XXZ tested with OBC/PBC at Delta=1, 1.2 (spectrum), 0, 1 (correlations), -0.5, 0.9, 1 (FSS). About 2% errors at the BKT point, decaying with L. No attractive-side breakdown reported. Arguments only for Delta<=-1 failing (no Lorentz invariance).
- Mendes-Santos, Giudici, Dalmonte, Rajabpour, arXiv:1906.00471, PRB 100, 155122 (2019) [PDF read via summary]. NB: Calabrese is not an author. Delta=0, 0.5, 0.9 (no Delta<0 numerics). Norm distance decays as L^{-x}, x conjectured eta*K. Exponent mismatches of 8-20% at Delta=0.5 at small L.
- Zhang, Calabrese, Dalmonte, Rajabpour, arXiv:2003.00315, SciPost Phys. Core 2, 007 (2020) [abstract only]. XX and Ising only, trace distance ~ l^-2. Not XXZ.
- Eisler & Peschel arXiv:1805.00078 (finite free-fermion chains) and 1902.04474: found, not read in detail. Free fermions only.
- Cardy & Tonni arXiv:1608.01283, J. Stat. Mech. (2016) 123103 [PDF read via summary, Sec. 3.5].
None of these tests Tr(Delta rho K_A) for a particle excitation on the attractive side. The specific probe is new-ish in form, but the conclusion (lattice BW holds for critical XXZ with percent-level finite-size corrections) is known. Arxiv numbers given in the brief are correct.

## 5. Overclaiming in RESULTS.md
- (HIGH) The Delta=-0.6 "3-7% below 1, needs extended precision" statement is superseded: with extended precision it is 0.97-0.99 and rising with l.
- (MEDIUM) "Trusted" values from the floor scan are lower bounds, not converged values.
- (MEDIUM) "Gravity sourced by modular energy is as local as in the free case": the data show Delta-dependent offsets of -3% to +4% at l<=9, of the same size as offset ambiguities. It is consistent with locality but does not establish it. Drop the gravity sentence or label it interpretation.
- (LOW) "First-law test" wording; free control quoted as 1.002 (true 1.009); docstring projection claim only valid at Delta=0.
- (LOW) "Known" section: fine in spirit; add correct authors and refs as above.

Suggested next step: increase l at fixed l/N (DMRG or the refined ED here up to N=20-22) and fit the effective v or cut offset per Delta. Alternatively, compare against the BW form directly at the operator level (Giudici et al. style) rather than via one state.
