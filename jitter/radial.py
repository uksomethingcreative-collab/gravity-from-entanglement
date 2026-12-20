"""Srednicki radial lattice (3+1D massless scalar, sphere of radius n, N radial sites, angular momentum l summed with weight 2l+1):
K_l = tridiagonal: diag_j = ((j+1/2)^2 + (j-1/2)^2)/j^2 + l(l+1)/j^2  (j=1: (3/2)^2 + l(l+1)), offdiag_j = -(j+1/2)^2/(j(j+1)).
Area-law coefficients S ~ s n^2, C ~ c n^2: compare C/S with the cubic-lattice values (3.5-3.8) and the literature (~5)."""
import numpy as np
from capacity import SC_b
N=120; lmax=2000
def mode(l):
    j=np.arange(1,N+1,dtype=float)
    d=((j+.5)**2+(j-.5)**2)/j**2+l*(l+1)/j**2; d[0]=1.5**2+l*(l+1)
    o=-(j[:-1]+.5)**2/(j[:-1]*(j[:-1]+1))
    K=np.diag(d)+np.diag(o,1)+np.diag(o,-1); w,v=np.linalg.eigh(K); s=np.sqrt(w)
    return (v/s)@v.T/2,(v*s)@v.T/2
ns=(10,15,20,25,30); S={n:0.0 for n in ns}; C={n:0.0 for n in ns}
for l in range(lmax+1):
    X,P=mode(l); small=True
    for n in ns:
        nu=np.sqrt(np.abs(np.linalg.eigvals(X[:n,:n]@P[:n,:n]).real)); s,c=SC_b(nu)
        S[n]+=(2*l+1)*s; C[n]+=(2*l+1)*c
        if (2*l+1)*s>1e-9*S[n]: small=False
    if small and l>50: print("converged at l = %d"%l); break
for n in ns: print("n = %2d  S = %9.3f  C = %9.3f  C/S = %.3f  S/n^2 = %.4f  C/n^2 = %.4f"%(n,S[n],C[n],C[n]/S[n],S[n]/n**2,C[n]/n**2))
nn=np.array(ns,float)
for name,D in (('S',S),('C',C)):
    p=np.polyfit(nn,[D[x] for x in ns],2); print("%s fit: %.4f n^2 + %.3f n + %.2f"%(name,*p))
pS=np.polyfit(nn,[S[x] for x in ns],2)[0]; pC=np.polyfit(nn,[C[x] for x in ns],2)[0]; print("area-coefficient ratio C/S = %.3f"%(pC/pS))
