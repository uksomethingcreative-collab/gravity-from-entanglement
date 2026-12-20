"""(2) Does the 'minus half vacuum' split matter? Compare R from S_full = S_chiral(L) and S_R = S_chiral - S_vac/2 as L grows (beta=10),
against exact lattice thermodynamics R = 1.013248. Reuses the referee's lattice code (read-only import)."""
import sys, numpy as np
sys.path.insert(0, '/home/claude/gravity-from-entanglement/referee/qnec')
from check_thermal import N, k, eps, corr_row, S_int, nv, cv
b = 10.; nc = nv.copy(); R = k > 0; nc[R] = 1/(np.exp(np.clip(b*eps[R], -700, 700))+1); cc = corr_row(nc); T = np.sum(eps*(nc-nv))/N
for L in (30, 100, 200, 400):
    Ls = np.arange(L-2, L+3); Sc = np.array([S_int(cc, l) for l in Ls]); Sv = np.array([S_int(cv, l) for l in Ls])
    for lab, S in (("S_chiral - S_vac/2", Sc-Sv/2), ("S_chiral (no split)", Sc)):
        Sp = (S[4]-S[0])/4; Spp = (S[4]-2*S[2]+S[0])/4
        print("L=%4d %-20s S'=%.6f  R=%.6f" % (L, lab, Sp, (Spp+6*Sp**2)/(2*np.pi*T)), flush=True)
print("exact thermodynamic limit (beta=10): R = 1.013248, s = 0.053824; no-split S_chiral has S' = s + 1/(6L) + ...")
