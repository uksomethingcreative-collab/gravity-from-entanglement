"""Given the local first law (equilibrium.py), the balance rule is Poisson's equation for the conformal factor psi:
lap(psi) = -4 pi G delta eps. Solve it on the lattice with the excitation's actual energy distribution and compare the fall-off with
the raw entanglement response (~1/r^4). Then 'induced gravity': if space's own entanglement is the field's vacuum entanglement,
eta = dS/dA (area-law coefficient), G = 1/(4 eta) in lattice units."""
import numpy as np
from emergent import lap
L=16; c=L//2; K,idx=lap(L,3); n=L**3
w2,v=np.linalg.eigh(K); w=np.sqrt(w2); X=(v/w)@v.T/2; P=(v*w)@v.T/2
ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
dX=2*np.outer(g,g); dP=2*np.outer(h,h)
nb=[np.nonzero(K[i]<0)[0] for i in range(n)]
deps=np.array([0.5*dP[i,i]+0.25*sum(dX[i,i]+dX[j,j]-2*dX[i,j] for j in nb[i])+0.5*(6-len(nb[i]))*dX[i,i] for i in range(n)])
psi=np.linalg.solve(K,4*np.pi*deps)          # G = 1 here; lattice Laplacian is -K
rs=np.arange(1,7); pr=np.array([psi[idx[c+r,c,c]] for r in rs])
print("psi(r) along x, r=1..6:",np.round(pr,4)," local slopes:",np.round(np.diff(np.log(pr))/np.diff(np.log(rs)),2))
print("compare 4*pi*E/(4*pi*r) = E/r with E=%.3f:"%deps.sum(),np.round(deps.sum()/rs,4))
# area-law coefficient of the field's own vacuum entanglement
coords=np.array(np.unravel_index(np.arange(n),(L,)*3)).T
def S(sites):
    Xb=X[np.ix_(sites,sites)]; Pb=P[np.ix_(sites,sites)]
    nu=np.sqrt(np.clip(np.linalg.eigvals(Xb@Pb).real,0.25,None)); nu=nu[nu>0.5+1e-12]
    return np.sum((nu+.5)*np.log(nu+.5)-(nu-.5)*np.log(nu-.5))
A=[];Ss=[]
for R in (2,2.5,3,3.5,4,4.5):
    s=np.nonzero(np.linalg.norm(coords-c,axis=1)<=R+1e-9)[0]; Reff=(3*len(s)/(4*np.pi))**(1/3)
    A.append(4*np.pi*Reff**2); Ss.append(S(s))
eta=np.polyfit(A,Ss,1)[0]
print("vacuum entanglement of balls: S =",np.round(Ss,3)," -> area-law coefficient eta = %.4f per unit area (lattice units)"%eta)
print("induced Newton constant G = 1/(4 eta) = %.2f lattice units (one scalar field, cutoff = lattice spacing)"%(1/(4*eta)))
