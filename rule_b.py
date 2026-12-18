"""Rule B test: classical lump (coherent state of the same localised mode as equilibrium.py, energy = 2.198).
Entanglement: displacement leaves the covariance unchanged -> delta S_B = 0 for every ball (exact).
Modular energy: delta<K_B> = 1/2 mu^T H_x mu (pi = 0 for real amplitude). Compare with the local prediction 2 pi sum beta delta eps."""
import numpy as np
from emergent import lap
L=16; c=L//2; K,idx=lap(L,3); n=L**3
w2,v=np.linalg.eigh(K); w=np.sqrt(w2); X=(v/w)@v.T/2; P=(v*w)@v.T/2
coords=np.array(np.unravel_index(np.arange(n),(L,)*3)).T
ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w))
mu=2*g                                   # <x> for coherent amplitude alpha = 1 (energy = sum w f^2)
E=np.sum(w*f**2)
nb=[np.nonzero(K[i]<0)[0] for i in range(n)]
deps=np.array([0.25*sum((mu[i]-mu[j])**2 for j in nb[i])+0.5*(6-len(nb[i]))*mu[i]**2 for i in range(n)])
print("coherent lump: energy %.4f (sum of local energy %.4f); covariance unchanged -> delta S = 0 for every region"%(E,deps.sum()))
def modular(sites):
    Xb=X[np.ix_(sites,sites)]; Pb=P[np.ix_(sites,sites)]
    ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(nu2); eps=np.log((nu+.5)/(nu-.5))
    Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; return Qinv.T@np.diag(eps)@Qinv
print(" R d | delta S (entanglement) | delta<K> (modular energy) | local 2 pi sum beta deps | ratio")
for R in (3,4):
    for d in (0,1,2):
        x0=np.array([c+d,c,c]); r=np.linalg.norm(coords-x0,axis=1); s=np.nonzero(r<=R+1e-9)[0]
        Hx=modular(s); dK=0.5*mu[s]@Hx@mu[s]; Reff=(3*len(s)/(4*np.pi))**(1/3)
        pred=2*np.pi*np.sum((Reff**2-r[s]**2)/(2*Reff)*deps[s])
        print(" %d %d | 0 (exact)              | %.4f                    | %.4f                   | %.3f"%(R,d,dK,pred,dK/pred))
