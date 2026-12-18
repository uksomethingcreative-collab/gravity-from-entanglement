"""Harder version: balls of radius 4 whose centre is offset by d = 0..3 from the particle (energy near the edge), for m = 0, 0.5, 1."""
import numpy as np
from emergent import lap
L=16; c=L//2; Klap,idx=lap(L,3); n=L**3
coords=np.array(np.unravel_index(np.arange(n),(L,)*3)).T; nb=[np.nonzero(Klap[i]<0)[0] for i in range(n)]
for m in (0.0,0.5,1.0):
    K=Klap+np.eye(n)*m*m; w2,v=np.linalg.eigh(K); w=np.sqrt(w2); X=(v/w)@v.T/2; P=(v*w)@v.T/2
    ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
    dX=2*np.outer(g,g); dP=2*np.outer(h,h)
    deps=np.array([0.5*dP[i,i]+0.25*sum(dX[i,i]+dX[j,j]-2*dX[i,j] for j in nb[i])+0.5*(6-len(nb[i]))*dX[i,i]+0.5*m*m*dX[i,i] for i in range(n)])
    row=[]
    for d in (0,1,2,3):
        x0=np.array([c+d,c,c]); r=np.linalg.norm(coords-x0,axis=1); s=np.nonzero(r<=4+1e-9)[0]
        Xb=X[np.ix_(s,s)]; Pb=P[np.ix_(s,s)]; ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
        nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(np.clip(nu2,0.25+1e-14,None)); eps=np.log((nu+.5)/(nu-.5))
        Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; Q=Xh@U/np.sqrt(nu)
        dK=0.5*(np.sum((Qinv.T@np.diag(eps)@Qinv)*dX[np.ix_(s,s)])+np.sum((Q@np.diag(eps)@Q.T)*dP[np.ix_(s,s)]))
        Reff=(3*len(s)/(4*np.pi))**(1/3); pred=2*np.pi*np.sum((Reff**2-r[s]**2)/(2*Reff)*deps[s])
        row.append("d=%d: %.3f"%(d,dK/pred))
    print("m=%.1f (mR=%.1f): "%(m,m*4)+"  ".join(row),flush=True)
