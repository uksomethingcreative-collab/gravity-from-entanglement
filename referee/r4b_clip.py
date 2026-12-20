# sensitivity of d<K_B> to the symplectic-eigenvalue clip used in full_model.py (nu^2 >= 0.25 + delta)
import numpy as np
L=14; c=L//2; n=L**3; m2=0.25
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
D=np.zeros((n,n)); D[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); D[a,b]=-1; D[b,a]=-1
def vac(mm):
    w2,v=np.linalg.eigh(D+mm*np.eye(n)); w=np.sqrt(w2); return w,v,(v/w)@v.T/2,(v*w)@v.T/2
w,v,X,P=vac(m2); _,_,Xp,Pp=vac(m2+.01); _,_,Xm,Pm=vac(m2-.01); dXb=(Xp-Xm)/.02; dPb=(Pp-Pm)/.02
ic=idx[c,c,c]; f=v[ic]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2)); dXa=2*np.outer(g,g); dPa=2*np.outer(h,h)
for R,off in ((3,0),(4,0),(4,2)):
    x0=np.array([c+off,c,c]); r=np.linalg.norm(xyz-x0,axis=1); s=np.nonzero(r<=R+1e-9)[0]; ix=np.ix_(s,s)
    Xb=X[ix];Pb=P[ix]; ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    nu2,U=np.linalg.eigh(Xh@Pb@Xh)
    print("R=%d off=%d: %d modes; min nu^2-0.25 = %.1e; #modes with nu^2-0.25<1e-12: %d"%(R,off,len(s),nu2.min()-.25,(nu2-.25<1e-12).sum()))
    for dl in (1e-14,1e-12,1e-10,1e-8):
        nu=np.sqrt(np.clip(nu2,0.25+dl,None)); eps=np.log((nu+.5)/(nu-.5))
        Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; Q=Xh@U/np.sqrt(nu); Hx=Qinv.T@np.diag(eps)@Qinv; Hp=Q@np.diag(eps)@Q.T
        ka=0.5*(np.sum(Hx*dXa[ix])+np.sum(Hp*dPa[ix])); kb=0.5*(np.sum(Hx*dXb[ix])+np.sum(Hp*dPb[ix]))
        # occupation change of each modular mode for the particle: dn_k = (dx'_kk + dp'_kk)/2
        dn=0.5*(np.diag(Qinv@dXa[ix]@Qinv.T)+np.diag(Q.T@dPa[ix]@Q))
        big=nu2-.25<1e-12
        print("   clip %.0e: dK particle %.4f, dK vac-shift %.4f | particle dn in near-pure modes %.2e, their eps share of dK %.3f"%(dl,ka,kb,dn[big].sum(),0.5*np.sum((eps*dn)[big])*2/ka if ka else 0))
