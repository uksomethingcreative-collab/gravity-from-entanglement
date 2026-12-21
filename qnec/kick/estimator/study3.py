import numpy as np, sys
from study import series
def est(w):
    v=[]
    for k in (0,1):
        for dl in (0,.25,.5,.75):
            L,T=series(w,dl,k=k); a=T>0.05*T.max(); v.append((k,L[a].sum()/(2*np.pi*T[a].sum())))
    r0=np.mean([x for k,x in v if k==0]); r1=np.mean([x for k,x in v if k==1]); return abs(1-r0),abs(1-r1),abs(1-(r0+r1)/2)
ws=[int(a) for a in sys.argv[1:]]
for w in ws:
    a,b,c=est(w); print("w=%2d  parity0 %.5f  parity1 %.5f  both %.5f"%(w,a,b,c),flush=True)
