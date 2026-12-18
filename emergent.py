"""Option 2 toy: space from entanglement, and does energy bend it like gravity?
Lattice of coupled oscillators (free scalar field), H = 1/2 sum p^2 + 1/2 x^T K x, K = w0^2 + dw^2 (defect sites) + k * lattice Laplacian.
Ground state is Gaussian: <xx> = K^{-1/2}/2, <pp> = K^{1/2}/2. Mutual information between two sites from the symplectic eigenvalues.
Emergent distance (Cao, Carroll, Michalakis 2016): d_ij = -log(I_ij / I_ref). Measure the change in nearest-neighbour emergent
distance around a defect vs r; gravity (weak field, 3D) stretches radial proper distance by ~ 1/r, proportional to mass, additive."""
import numpy as np, sys
def lap(L,dim,periodic=False):
    n=L**dim; idx=np.arange(n).reshape((L,)*dim); K=np.zeros((n,n))
    for ax in range(dim):
        i=idx.ravel(); K[i,i]+=2                       # fixed (Dirichlet) edges unless periodic
        if periodic: nb=np.roll(idx,-1,axis=ax).ravel(); K[i,nb]-=1; K[nb,i]-=1
        else:
            a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); K[a,b]-=1; K[b,a]-=1
    return K,idx
def ground(K):
    w,v=np.linalg.eigh(K); s=np.sqrt(w)
    X=(v/s)@v.T/2; P=(v*s)@v.T/2; return X,P
def S1(x,p):  # single mode entropy, nu = sqrt(x p)
    nu=np.sqrt(x*p); return (nu+.5)*np.log(nu+.5)-(nu-.5)*np.log(nu-.5) if nu>.5+1e-12 else 0.0
def S2(X,P,i,j):
    Xs=X[np.ix_([i,j],[i,j])]; Ps=P[np.ix_([i,j],[i,j])]
    nus=np.sqrt(np.abs(np.linalg.eigvals(Xs@Ps)))
    return sum((n+.5)*np.log(n+.5)-(n-.5)*np.log(n-.5) for n in nus if n>.5+1e-12)
def MI(X,P,i,j): return S1(X[i,i],P[i,i])+S1(X[j,j],P[j,j])-S2(X,P,i,j)
def profile(L,dim,w0,defects,dw2):
    K,idx=lap(L,dim); n=L**dim; K+=np.eye(n)*w0**2
    for d in defects: K[idx[d],idx[d]]+=dw2
    X,P=ground(K); return X,P,idx
