"""Is C/S regulator-dependent? Same continuum field (massless scalar), different lattice regularisations:
  NN   : standard nearest-neighbour Laplacian
  NNN  : nearest + diagonal neighbours (isotropic 9-point stencil in 2D)
  4th  : fourth-order stencil along axes (-1/12, 4/3, -5/2, 4/3, -1/12)
  mass : NN with a small mass m^2 = 0.01 (IR change only)
All normalised so that small-k dispersion is k^2. 2D, Dirichlet box L = 56, disks R = 4..16."""
import numpy as np
from capacity import SC_b
L=56; n=L*L; idx=np.arange(n).reshape(L,L)
def stencil(offsets):
    K=np.zeros((n,n))
    for (dx,dy),w in offsets.items():
        for x in range(L):
            for y in range(L):
                X,Y=x+dx,y+dy
                if 0<=X<L and 0<=Y<L: K[idx[x,y],idx[X,Y]]+=w
    return K
nn={(0,0):4,(1,0):-1,(-1,0):-1,(0,1):-1,(0,-1):-1}
nnn={(0,0):10/3,(1,0):-2/3,(-1,0):-2/3,(0,1):-2/3,(0,-1):-2/3,(1,1):-1/6,(1,-1):-1/6,(-1,1):-1/6,(-1,-1):-1/6}
f4={(0,0):5.0}
for s in (1,-1):
    f4[(s,0)]=-4/3; f4[(0,s)]=-4/3; f4[(2*s,0)]=1/12; f4[(0,2*s)]=1/12
cases={'NN':stencil(nn),'NNN':stencil(nnn),'4th':stencil(f4),'mass':stencil(nn)+0.01*np.eye(n)}
c=(L-1)/2; grid=np.indices((L,L)).reshape(2,-1).T; d2=np.sum((grid-c)**2,axis=1)
radii=(4,6,8,12,16)
res={}
for name,K in cases.items():
    K=K+1e-7*np.eye(n); w,v=np.linalg.eigh(K); w=np.clip(w,1e-12,None); s=np.sqrt(w)
    X=(v/s)@v.T/2; P=(v*s)@v.T/2; row=[]
    for R in radii:
        sel=np.where(d2<=R*R)[0]; nu=np.sqrt(np.abs(np.linalg.eigvals(X[np.ix_(sel,sel)]@P[np.ix_(sel,sel)]).real))
        row.append(SC_b(nu))
    res[name]=row
    # area-law coefficients: fit S, C = alpha*R + beta (+ small) over R
    Rs=np.array(radii,float); S=np.array([r[0] for r in row]); C=np.array([r[1] for r in row])
    aS=np.polyfit(Rs,S,1)[0]; aC=np.polyfit(Rs,C,1)[0]
    print("%-5s C/S at R = %s: %s | area-law slopes: S %.4f, C %.4f, ratio %.3f"%(name,radii," ".join("%.3f"%(r[1]/r[0]) for r in row),aS,aC,aC/aS),flush=True)
