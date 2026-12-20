"""3D check of regulator (in)dependence of C/S: NN vs fourth-order stencil vs softer 18-neighbour stencil (axis + face diagonals), Dirichlet L = 20."""
import numpy as np
from capacity import SC_b
L=20; n=L**3; idx=np.arange(n).reshape(L,L,L)
def stencil(offs):
    K=np.zeros((n,n)); g=np.indices((L,L,L)).reshape(3,-1).T
    for off,w in offs.items():
        G2=g+np.array(off); ok=np.all((G2>=0)&(G2<L),axis=1)
        K[idx[tuple(g[ok].T)],idx[tuple(G2[ok].T)]]+=w
    return K
nn={(0,0,0):6.0}; f4={(0,0,0):7.5}; fd={(0,0,0):6.0}
for ax in range(3):
    for s in (1,-1):
        e=[0,0,0]; e[ax]=s; nn[tuple(e)]=-1.0; f4[tuple(e)]=-4/3; e2=[0,0,0]; e2[ax]=2*s; f4[tuple(e2)]=1/12
# softer 18-neighbour stencil (axis + face diagonals), small-k dispersion k^2: centre 4, axis -1/3, face diagonals -1/6
fd={(0,0,0):4.0}
for ax in range(3):
    for s in (1,-1):
        e=[0,0,0]; e[ax]=s; fd[tuple(e)]=-1/3
for a in range(3):
    for b in range(a+1,3):
        for s in (1,-1):
            for t in (1,-1):
                e=[0,0,0]; e[a]=s; e[b]=t; fd[tuple(e)]=-1/6
grid=np.indices((L,L,L)).reshape(3,-1).T; c=(L-1)/2; d2=np.sum((grid-c)**2,axis=1)
for name,offs in (('NN',nn),('4th',f4),('face-diag',fd)):
    K=stencil(offs)+1e-7*np.eye(n); w,v=np.linalg.eigh(K); s=np.sqrt(np.clip(w,1e-12,None)); X=(v/s)@v.T/2; P=(v*s)@v.T/2
    rows=[]
    for R in (3,4,5,6):
        sel=np.where(d2<=R*R)[0]; nu=np.sqrt(np.abs(np.linalg.eigvals(X[np.ix_(sel,sel)]@P[np.ix_(sel,sel)]).real)); rows.append(SC_b(nu))
    print("%-9s S at R=3..6: %s | C/S: %s"%(name," ".join("%.3f"%r[0] for r in rows)," ".join("%.3f"%(r[1]/r[0]) for r in rows)),flush=True)
