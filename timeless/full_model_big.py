"""Test 2 on a bigger grid (18^3 = 5832 sites, regions of radius 2, 3, 4 centred on every site = 17496 balances).
Same physics as full_model.py; memory-lean: vacuum-shift derivative analytic (dX/dm2 = -K^{-3/2}/4, dP/dm2 = K^{-1/2}/4), sparse C."""
import numpy as np, scipy.sparse as sp, time, itertools, sys
L=int(sys.argv[1]) if len(sys.argv)>1 else 18; c=L//2; n=L**3; m2=0.25; G=1.0; RADII=(2,3,4)
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
Klap=np.zeros((n,n)); Klap[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); Klap[a,b]=-1; Klap[b,a]=-1
t0=time.time()
w2,v=np.linalg.eigh(Klap+np.eye(n)*m2); w=np.sqrt(w2)
X=(v/w)@v.T/2; P=(v*w)@v.T/2; dXb=-(v/w**3)@v.T/4; dPb=(v/w)@v.T/4
ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2)); Ea=np.sum(w*f**2)
Kinv=(v/w2)@v.T*0  # placeholder freed below
del v
Kinv=np.linalg.inv(Klap)
print("L=%d setup %.0fs, E=%.3f"%(L,time.time()-t0,Ea),flush=True)
ri=[];ci=[];vals=[];dKa=[];dKb=[];areas=[];interior=[]
for k,(R,x0) in enumerate(itertools.product(RADII,xyz)):
    r=np.linalg.norm(xyz-x0,axis=1); s=np.nonzero(r<=R+1e-9)[0]
    Reff=(3*len(s)/(4*np.pi))**(1/3); be=(Reff**2-r[s]**2)/(2*Reff)
    ri+= [k]*len(s); ci+=list(s); vals+=list(be)
    ix=np.ix_(s,s); Xb=X[ix]; Pb=P[ix]; ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(np.clip(nu2,0.25+1e-14,None)); eps=np.log((nu+.5)/(nu-.5))
    Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; Q=Xh@U/np.sqrt(nu); Hx=Qinv.T@np.diag(eps)@Qinv; Hp=Q@np.diag(eps)@Q.T
    gs=g[s]; hs=h[s]
    dKa.append(gs@Hx@gs+hs@Hp@hs)                     # 1/2 Tr(H dGamma) with dX = 2 g g^T, dP = 2 h h^T
    dKb.append(0.5*(np.sum(Hx*dXb[ix])+np.sum(Hp*dPb[ix])))
    areas.append(4*np.pi*Reff**2); interior.append(np.all(x0-R>=0) and np.all(x0+R<=L-1))
    if k%3000==0: print("  region %d / %d (%.0fs)"%(k,len(RADII)*n,time.time()-t0),flush=True)
C=sp.csr_matrix((vals,(ri,ci)),shape=(len(RADII)*n,n)); dKa=np.array(dKa); dKb=np.array(dKb); areas=np.array(areas); interior=np.array(interior)
CtC=(C.T@C).toarray(); sc=np.trace(CtC)/np.trace(Kinv)
def shape(t,lam=1e-3): u=np.linalg.solve(CtC+lam*sc*Kinv,C.T@t); return -Kinv@u
rs=np.arange(1,c)
prof=lambda p: np.array([p[idx[c+r,c,c]] for r in rs])
newt=prof(Kinv@(4*np.pi*G*Ea*np.eye(n)[ic]))
for lam in (1e-4,1e-3,1e-2):
    pa=prof(shape(-2*G*dKa,lam))
    print("(a) lam %.0e psi r/(G E) at r=1..%d: %s | ratio to lattice Newton in same box: %s"%(lam,c-1,np.array2string(pa*rs/(G*Ea),precision=3),np.array2string(pa/newt,precision=2)),flush=True)
print("    lattice Newton in this box, psi r/(G E):",np.array2string(newt*rs/(G*Ea),precision=3))
deta=np.sum(dKb[interior]*areas[interior])/np.sum(areas[interior]**2); rem=dKb-deta*areas
pg=Kinv@(4*np.pi*G*0.5*np.diag(X))
for lam in (1e-4,1e-3,1e-2):
    pb=shape(-2*G*rem,lam); print("(b) lam %.0e vacuum: d eta %.5f, remainder rms %.1f%% of area part; pull at centre = %.2e of 'if it gravitated'"%(lam,deta,100*rem[interior].std()/np.abs(deta*areas[interior]).mean(),pb[ic]/pg[ic]),flush=True)
print("total %.0fs"%(time.time()-t0))
