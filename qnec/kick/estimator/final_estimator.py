"""Robust QNEC estimator (developed on the exact free chain, per referee step 1):
 R = mean over 4 sub-site kick offsets of 1/2 [ R_int(samples) + R_int(pair-averaged samples) ],
 R_int = sum_window (S''+6S'^2) / sum_window 2 pi T_kk, window T > 0.05 Tmax, two-site differences, T_kk = mix = (e + j/v)/2.
Pair-averaging shifts the sampling grid by half a step; averaging both cancels the period-2 aliasing seen on a unit-step w grid."""
import numpy as np, sys
import study
def Rint(dS,Te,Tj):
    d=2; Sp=(dS[2*d:]-dS[:-2*d])/(4*d); Spp=(dS[2*d:]-2*dS[d:-d]+dS[:-2*d])/(4*d*d); T=0.5*(Te+Tj)[d:-d]; L=Spp+6*Sp**2
    a=T>0.05*T.max(); return L[a].sum()/(2*np.pi*T[a].sum())
def R_robust_from_raw(dS,Te,Tj):
    pa=lambda x: 0.5*(x[1:]+x[:-1])
    return 0.5*(Rint(dS,Te,Tj)+Rint(pa(dS),pa(Te),pa(Tj)))
def R_robust(w):
    return np.mean([R_robust_from_raw(*study.series(w,dl,raw=True)) for dl in (0,.25,.5,.75)])
if __name__=="__main__":
    for w in [int(a) for a in sys.argv[1:]]:
        r=R_robust(w); print("w=%2d  R %.5f  |R-1| %.5f"%(w,r,abs(1-r)),flush=True)
