import numpy as np, time
from emergent import *
def slope(L,dim,R):
    c=L//2; X0,P0,idx=profile(L,dim,0.0,[],0.0); cc=(c,)*dim
    def b(X,P,r):
        a=list(cc); a[0]=c+r; bb=list(cc); bb[0]=c+r+1; return MI(X,P,idx[tuple(a)],idx[tuple(bb)])
    X,P,_=profile(L,dim,0.0,[cc],0.1)
    rs=np.array(R)+0.5; dd=np.array([-np.log(b(X,P,r)/b(X0,P0,r)) for r in R])
    return rs,dd,np.polyfit(np.log(rs),np.log(np.abs(dd)),1)[0]
t=time.time(); rs,dd,s=slope(64,2,range(1,12)); print("2D, 64x64: stretch %s | slope %.2f (entanglement prediction -2, Newton in 2D ~ log r i.e. slope 0 then -1 for the force) (%.0fs)"%(np.array2string(dd,formatter={'float_kind':lambda v:'%.1e'%v}),s,time.time()-t),flush=True)
t=time.time(); rs,dd,s=slope(20,3,range(1,6)); print("3D, 20^3: stretch %s | slope %.2f (prediction -4, Newton -1) (%.0fs)"%(np.array2string(dd,formatter={'float_kind':lambda v:'%.1e'%v}),s,time.time()-t))
# check the explanation directly: stretch vs squared correlator <x0 x_r>^2 (+<p0 p_r>^2)
L=20; c=L//2; X0,P0,idx=profile(L,3,0.0,[],0.0)
g=[X0[idx[c,c,c],idx[c+r,c,c]]**2 for r in range(2,7)]
print("squared correlator <x0 xr>^2 at r=2..6, log-log slope: %.2f"%np.polyfit(np.log(np.arange(2,7)),np.log(g),1)[0])
