"""Obstacle 2: does the balance survive for a heavy field? Same test as equilibrium.py with on-site mass m (Compton length 1/m).
For each m: (1) locality of the first law: exact delta<K_B> for a one-particle excitation at the centre vs the local
prediction 2 pi sum beta delta eps, balls R = 2, 3, 4 centred on it; (2) area-law coefficient eta of the vacuum (space's own
entanglement) -> induced G = 1/(4 eta)."""
import numpy as np, sys, time
from emergent import lap
L=16; c=L//2
Klap,idx=lap(L,3); n=L**3
coords=np.array(np.unravel_index(np.arange(n),(L,)*3)).T
nb=[np.nonzero(Klap[i]<0)[0] for i in range(n)]
def run(m):
    K=Klap+np.eye(n)*m*m
    w2,v=np.linalg.eigh(K); w=np.sqrt(w2); X=(v/w)@v.T/2; P=(v*w)@v.T/2
    ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
    dX=2*np.outer(g,g); dP=2*np.outer(h,h)
    deps=np.array([0.5*dP[i,i]+0.25*sum(dX[i,i]+dX[j,j]-2*dX[i,j] for j in nb[i])+0.5*(6-len(nb[i]))*dX[i,i]+0.5*m*m*dX[i,i] for i in range(n)])
    out=[]
    for R in (2,3,4):
        r=np.linalg.norm(coords-c,axis=1); s=np.nonzero(r<=R+1e-9)[0]
        Xb=X[np.ix_(s,s)]; Pb=P[np.ix_(s,s)]
        ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
        nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(np.clip(nu2,0.25+1e-14,None)); eps=np.log((nu+.5)/(nu-.5))
        Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; Q=Xh@U/np.sqrt(nu)
        Hx=Qinv.T@np.diag(eps)@Qinv; Hp=Q@np.diag(eps)@Q.T
        dK=0.5*(np.sum(Hx*dX[np.ix_(s,s)])+np.sum(Hp*dP[np.ix_(s,s)]))
        Reff=(3*len(s)/(4*np.pi))**(1/3); pred=2*np.pi*np.sum((Reff**2-r[s]**2)/(2*Reff)*deps[s])
        S=np.sum([(a+.5)*np.log(a+.5)-(a-.5)*np.log(a-.5) for a in nu if a>.5+1e-12])
        out.append((R,Reff,dK/pred,S,4*np.pi*Reff**2))
    eta=np.polyfit([o[4] for o in out],[o[3] for o in out],1)[0]
    return out,eta
for m in (0.0,0.1,0.25,0.5,1.0):
    t=time.time(); out,eta=run(m)
    print("m=%.2f (Compton length %s): "%(m,"inf" if m==0 else "%.1f"%(1/m))+"  ".join("R=%d (mR=%.2f): ratio %.3f"%(R,m*Re,ra) for R,Re,ra,_,_ in out)+" | eta %.4f -> G = %.2f (%.0fs)"%(eta,1/(4*eta),time.time()-t),flush=True)
