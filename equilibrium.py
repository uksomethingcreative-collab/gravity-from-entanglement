"""Option 2b: entanglement equilibrium (Jacobson 1505.04753) in the lattice toy.
Balance rule: for every ball B, delta(area entanglement) + delta S_matter = 0 at fixed volume. With a LOCAL modular Hamiltonian
(Bisognano-Wichmann form) delta S_matter = 2 pi Int_B beta(x) delta eps(x), beta = (R^2 - |x-x0|^2)/(2R), the rule is equivalent
to Poisson's equation for the conformal factor psi -> Newton (psi = G E / r; checked analytically: for psi = a/|x-c|,
delta A|_V = -4 pi a (R^2-d^2)/R, matching 2 pi E (R^2-d^2)/(2R) with a = G E).
Here we test the non-trivial input numerically: is the lattice's modular Hamiltonian local?
State: vacuum mixed with a one-particle excitation created by the field at the centre, rho = (1-e)|0><0| + e|1><1|.
First law (exact at first order): delta S_B = delta<K_B> = 1/2 Tr(H_B delta Gamma_B), H_B from the Williamson form of the reduced
vacuum covariance. Compare with the local prediction 2 pi sum_i beta_i delta eps_i."""
import numpy as np, sys, time
from emergent import lap
L=int(sys.argv[1]) if len(sys.argv)>1 else 16; dim=3; c=L//2; t0=time.time()
K,idx=lap(L,dim); n=L**3
w2,v=np.linalg.eigh(K); w=np.sqrt(w2)
X=(v/w)@v.T/2; P=(v*w)@v.T/2
coords=np.array(np.unravel_index(np.arange(n),(L,)*dim)).T
ic=idx[c,c,c]
f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f)                       # one-particle state x_c|0>, normalised
g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
dX=2*np.outer(g,g); dP=2*np.outer(h,h); E1=np.sum(w*f**2)
# local energy density change: eps_i = 1/2 p_i^2 + 1/4 sum_{j nb} (x_i-x_j)^2 (+ boundary)
nbrs=[[] for _ in range(n)]
for i in range(n):
    for j in np.nonzero(K[i]<0)[0]: nbrs[i].append(j)
deps=np.array([0.5*dP[i,i]+0.25*sum(dX[i,i]+dX[j,j]-2*dX[i,j] for j in nbrs[i]) + 0.5*(6-len(nbrs[i]))*dX[i,i] for i in range(n)])
print("L=%d: excitation energy %.4f, sum of local energy changes %.4f, fraction within r<=1: %.2f, r<=3: %.2f (%.0fs)"%(
    L,E1,deps.sum(),deps[np.linalg.norm(coords-c,axis=1)<=1.01].sum()/deps.sum(),deps[np.linalg.norm(coords-c,axis=1)<=3.01].sum()/deps.sum(),time.time()-t0),flush=True)
def modular(sites):
    Xb=X[np.ix_(sites,sites)]; Pb=P[np.ix_(sites,sites)]
    ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(nu2)
    eps=np.log((nu+.5)/(nu-.5))
    Q=Xh@U/np.sqrt(nu); Qinv=np.sqrt(nu)[:,None]*U.T@Xmh            # Q = X^1/2 U nu^-1/2
    Hx=Qinv.T@np.diag(eps)@Qinv; Hp=Q@np.diag(eps)@Q.T
    return Hx,Hp
print(" R  offset d | sites | dS_B = d<K_B> (exact) | local prediction 2pi sum beta deps | ratio")
for R in (2,3,4,5):
    for d in (0,1,2):
        x0=np.array([c+d,c,c]); r=np.linalg.norm(coords-x0,axis=1); sites=np.nonzero(r<=R+1e-9)[0]
        if np.linalg.norm(np.array([c,c,c])-x0)>R-1: continue
        Hx,Hp=modular(sites)
        dK=0.5*(np.sum(Hx*dX[np.ix_(sites,sites)])+np.sum(Hp*dP[np.ix_(sites,sites)]))
        Reff=(3*len(sites)/(4*np.pi))**(1/3)
        beta=(Reff**2-r[sites]**2)/(2*Reff)
        pred=2*np.pi*np.sum(beta*deps[sites])
        print("%2d  %d        | %4d  | %.4f                | %.4f                             | %.3f"%(R,d,len(sites),dK,pred,dK/pred),flush=True)
