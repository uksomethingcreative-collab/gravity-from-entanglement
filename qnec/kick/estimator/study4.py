import numpy as np, sys
from study import series
def est(w,m):
    v=[]
    for dl in (0,.25,.5,.75):
        L,T=series(w,dl,m=m); a=T>0.05*T.max(); v.append(L[a].sum()/(2*np.pi*T[a].sum()))
    return np.mean(v)
for w in [int(a) for a in sys.argv[1:]]:
    r0=est(w,0); r1=est(w,1); print("w=%2d  t0-parity0 %.5f  parity1 %.5f  both %.5f"%(w,abs(1-r0),abs(1-r1),abs(1-(r0+r1)/2)),flush=True)
