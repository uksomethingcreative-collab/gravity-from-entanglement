"""Control for xxz.py at Delta = 0: free fermions (XX chain = hopping 1/2), same bump perturbation, same boundary-interval
prediction, but via correlation matrices, so large N is possible. Should agree with ED at N = 14, and approach ratio 1 at large l?"""
import numpy as np
def gs(N,t):
    H=-(np.diag(t,1)+np.diag(t,-1)); e,u=np.linalg.eigh(H); occ=u[:,:N//2]; return occ@occ.T
def run(N,l,eps=1e-6,width=None):
    j=np.arange(N-1); centre=(l-1)/2; wd=width if width else l/5
    f=np.exp(-((j+0.5)-centre)**2/(2*wd**2)); f[j>=l-1]=0
    t0=0.5*np.ones(N-1); C0=gs(N,t0); C1=gs(N,t0*(1+eps*f)); Cm=gs(N,t0*(1-eps*f)); dC=(C1-Cm)/(2*eps)
    s=np.arange(l); z,Z=np.linalg.eigh(C0[np.ix_(s,s)]); z=np.clip(z,1e-15,1-1e-15); h=(Z*np.log((1-z)/z))@Z.T
    dK=np.sum(h*dC[np.ix_(s,s)])
    # bond energy of the ORIGINAL H: -t0 (c_j^dag c_{j+1} + h.c.) -> change = -2 t0 dC_{j,j+1}
    deb=-2*t0*dC[j,j+1]; de=np.zeros(N); de[:-1]+=deb/2; de[1:]+=deb/2
    x=np.arange(N)+1.0; L=N+1.0; lA=l+0.5
    beta=(L/np.pi)*(np.cos(np.pi*x/L)-np.cos(np.pi*lA/L))/np.sin(np.pi*lA/L)
    return dK, 2*np.pi*np.sum(beta[:l]*de[:l]), de
for N,ls in ((14,(4,6,8)),(400,(10,20,40,80,160))):
    for l in ls:
        dK,pred,de=run(N,l); print("N=%3d l=%3d  exact %+.5f  local %+.5f  ratio %.4f   energy change outside A: %.1e (inside %.1e)"%(N,l,dK,pred,dK/pred,np.sum(de[l:]),np.sum(de[:l])))
