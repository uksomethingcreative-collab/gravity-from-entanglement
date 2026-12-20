"""1D massless scalar chain (a c = 1 conformal field on a lattice, Dirichlet ends), N sites. Interval [x0-R, x0+R].
One-particle state created by a Gaussian-smeared field of width sigma (smooth, low energy). Exact delta<K> of the interval from the
Gaussian modular Hamiltonian, against the Bisognano-Wichmann local prediction 2 pi sum beta delta eps, beta = (Reff^2 - x^2)/(2 Reff),
Reff = R + 1/2. Also: a coherent state of the same mode (classical lump) -> same delta<K>, delta S = 0 exactly."""
import numpy as np
def setup(N,m2=0.0):
    K=np.diag(np.full(N,2.0+m2))+np.diag(-np.ones(N-1),1)+np.diag(-np.ones(N-1),-1)
    w2,v=np.linalg.eigh(K); w=np.sqrt(w2); return K,w,v,(v/w)@v.T/2,(v*w)@v.T/2
def particle(N,w,v,x0,sig,op="pi"):
    """op='phi': |1> ~ sum phi_i x_i |0>  (IR-dominated in a 1D massless field: not local);
       op='pi' : |1> ~ sum phi_i p_i |0>  (local, well-behaved)"""
    phi=np.exp(-(np.arange(N)-x0)**2/(2*sig**2))
    f=(v.T@phi)/np.sqrt(2*w) if op=="phi" else (v.T@phi)*np.sqrt(w/2)
    f/=np.linalg.norm(f)
    g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2)); return g,h,np.sum(w*f**2)
def energy_density(N,dX,dP):
    e=0.5*np.diag(dP).copy(); d=np.diag(dX)
    for i in range(N):
        for j in (i-1,i+1):
            e[i]+=0.25*((d[i]+d[j]-2*dX[i,j]) if 0<=j<N else d[i])
    return e
def modular_dK(X,P,s,g,h,clip=1e-14):
    Xb=X[np.ix_(s,s)]; Pb=P[np.ix_(s,s)]; ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    n2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(np.clip(n2,0.25+clip,None)); eps=np.log((nu+.5)/(nu-.5))
    a=(np.sqrt(nu)[:,None]*U.T@Xmh)@g[s]; b=(Xh@U/np.sqrt(nu)).T@h[s]
    return np.sum(eps*(a**2+b**2)), eps, eps*(a**2+b**2)
if __name__=="__main__":
    N=600; x0=N//2; K,w,v,X,P=setup(N)
    print("N=%d massless chain, particle width sigma = R/3, interval radius R:"%N)
    print("   R  sigma | exact d<K> | local 2pi sum beta deps | ratio | share of d<K> from modes with eps>25 | energy inside")
    import sys; op=sys.argv[1] if len(sys.argv)>1 else "pi"; print("excitation created by smeared", op)
    for R in (5,10,20,40,80,120):
        sig=R/3; g,h,E=particle(N,w,v,x0,sig,op); dX=2*np.outer(g,g); dP=2*np.outer(h,h); de=energy_density(N,dX,dP)
        s=np.arange(x0-R,x0+R+1); dK,eps,con=modular_dK(X,P,s,g,h)
        Re=R+0.5; beta=(Re**2-(s-x0)**2)/(2*Re); pred=2*np.pi*np.sum(beta*de[s])
        print("  %3d %5.1f | %9.4f | %9.4f | %.4f | %.1e | %.3f"%(R,sig,dK,pred,dK/pred,con[eps>25].sum()/dK,de[s].sum()/de.sum()),flush=True)
