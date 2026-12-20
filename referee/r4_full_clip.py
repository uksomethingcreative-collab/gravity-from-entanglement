# Claim 4: independent re-implementation + diagnostics of timeless/full_model.py
import numpy as np, time, itertools, sys
CLIP=float(sys.argv[1])
t0=time.time(); L=14; c=L//2; n=L**3; m2=0.25; G=1.0; RADII=(2,3,4)
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
D=np.zeros((n,n))
for i,p in enumerate(xyz):
    D[i,i]=6
    for ax in range(3):
        for sgn in (-1,1):
            q=p.copy(); q[ax]+=sgn
            if 0<=q[ax]<L: D[i,idx[tuple(q)]]=-1
def vac(mm):
    w2,v=np.linalg.eigh(D+mm*np.eye(n)); w=np.sqrt(w2); return w,v,(v/w)@v.T/2,(v*w)@v.T/2
w,v,X,P=vac(m2)
def symp(Xb,Pb):  # symplectic eigenvalues via eigenvalues of Xb Pb
    return np.sqrt(np.clip(np.linalg.eigvals(Xb@Pb).real,0.25,None))
def Sgauss(nu):
    nu=nu[nu>0.5+1e-12]; return np.sum((nu+.5)*np.log(nu+.5)-(nu-.5)*np.log(nu-.5))
def modH(Xb,Pb):  # Williamson via a different route: S such that S X S^T = diag(nu) ... using Cholesky
    Lx=np.linalg.cholesky(Xb)                # Xb = Lx Lx^T
    nu2,U=np.linalg.eigh(Lx.T@Pb@Lx); nu=np.sqrt(np.clip(nu2,0.25+CLIP,None))
    eps=np.log((nu+.5)/(nu-.5))
    A=np.linalg.solve(Lx,np.eye(len(Xb)))     # Lx^-1
    T=(np.sqrt(nu)[:,None]*U.T)@A            # x' = T x  -> <x'x'> = nu
    Ti=np.linalg.inv(T)                        # p' = Ti^T p
    return T.T@np.diag(eps)@T, Ti@np.diag(eps)@Ti.T
# particle
ic=idx[c,c,c]; f=v[ic]/np.sqrt(2*w); f/=np.linalg.norm(f); E=np.sum(w*f*f)
g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2)); dXa=2*np.outer(g,g); dPa=2*np.outer(h,h)
# old-Hamiltonian local energy density change: H = 1/2 p.p + 1/2 x.(D+m2)x ; split per site symmetrically
Hm=D+m2*np.eye(n)
def deps(dX,dP): return 0.5*np.diag(dP)+0.5*np.sum(Hm*dX,axis=1)
de_a=deps(dXa,dPa); print("particle E=%.4f, sum deps=%.4f"%(E,de_a.sum()))
# vacuum shift
d=0.01; _,_,Xp,Pp=vac(m2+d); _,_,Xm,Pm=vac(m2-d); dXb=(Xp-Xm)/(2*d); dPb=(Pp-Pm)/(2*d)
de_b=deps(dXb,dPb)
print("vacuum shift: OLD-Hamiltonian energy change per unit dm2: total %.2e, centre site %.2e  vs <phi^2>/2 at centre %.4f, total %.2f"%(de_b.sum(),de_b[ic],X[ic,ic]/2,np.trace(X)/2))
rows=[];dKa=[];dKb=[];Rl=[];x0l=[];chk=[]
for R,x0 in itertools.product(RADII,xyz):
    r=np.linalg.norm(xyz-x0,axis=1); s=np.nonzero(r<=R+1e-9)[0]
    Reff=(3*len(s)/(4*np.pi))**(1/3); beta=np.zeros(n); beta[s]=(Reff**2-r[s]**2)/(2*Reff)
    ix=np.ix_(s,s); Hx,Hp=modH(X[ix],P[ix])
    dKa.append(0.5*(np.sum(Hx*dXa[ix])+np.sum(Hp*dPa[ix]))); dKb.append(0.5*(np.sum(Hx*dXb[ix])+np.sum(Hp*dPb[ix])))
    rows.append(beta); Rl.append(R); x0l.append(x0)
    if np.all(x0==c) : chk.append((R,dKb[-1],(Sgauss(symp(Xp[ix],Pp[ix]))-Sgauss(symp(Xm[ix],Pm[ix])))/(2*d)))
C=np.array(rows); dKa=np.array(dKa); dKb=np.array(dKb); Rl=np.array(Rl); x0l=np.array(x0l)
print("first-law check (centre balls): R, d<K>/dm2, dS/dm2 by finite difference:",[(R,round(a,4),round(b,4)) for R,a,b in chk])
print("balances %.0fs"%(time.time()-t0),flush=True)
# (a) unregularised least squares
u,res,rk,sv=np.linalg.lstsq(C,-2*G*dKa,rcond=None)
print("rank C =",rk,"of",n,"; cond =%.1e"%(sv[0]/sv[-1]))
Dinv=np.linalg.inv(D); psi=-Dinv@u
Meff=-u.sum()/(4*np.pi*G)
print("(a) M_eff = -sum(lap psi)/(4 pi G) = %.3f vs E = %.3f; fraction of -u/(4piG) within r<=1: %.2f"%(Meff,E,(-u/(4*np.pi))[np.linalg.norm(xyz-c,axis=1)<=1.01].sum()/Meff))
newt=Dinv@(4*np.pi*G*de_a)     # Dirichlet Newton from the actual old-H energy density
newtp=Dinv@(4*np.pi*G*E*np.eye(n)[ic])
rr=np.arange(1,6); pr=lambda p: np.array([p[idx[c+k,c,c]] for k in rr])
print("    unregularised psi r/(GE):",np.round(pr(psi)*rr/E,3))
print("    psi / Dirichlet-Newton(point E):",np.round(pr(psi)/pr(newtp),3)," psi / Dirichlet-Newton(true deps):",np.round(pr(psi)/pr(newt),3))
print("    Dirichlet-Newton(point) psi r/(GE) itself:",np.round(pr(newtp)*rr/E,3))
# least squares residual relative
print("    relative residual |C u - b|/|b| = %.2e"%(np.linalg.norm(C@u+2*G*dKa)/np.linalg.norm(2*G*dKa)))
# (b) R dependence of interior dK
interior=np.array([np.all(x-R>=0) and np.all(x+R<=L-1) for R,x in zip(Rl,x0l)])
for R in RADII:
    sel=interior&(Rl==R); Reff=(3*np.count_nonzero(C[np.nonzero(sel)[0][0]])/(4*np.pi))**(1/3)
    pred=2*np.pi*np.sum(C[np.nonzero(sel)[0][0]]*X[ic,ic]/2)
    print("    R=%d Reff=%.3f: interior dK/dm2 mean %.4f sd %.4f ; area fit %.4f ; 'if vacuum energy gravitated' 2pi sum beta <phi^2>/2 = %.2f"%(R,Reff,dKb[sel].mean(),dKb[sel].std(),-0.01311*4*np.pi*Reff**2,pred))
Re=np.array([(3*np.count_nonzero(C[np.nonzero(interior&(Rl==R))[0][0]])/(4*np.pi))**(1/3) for R in RADII]); y=np.array([dKb[interior&(Rl==R)].mean() for R in RADII])
co=np.linalg.solve(np.vstack([Re**2,Re**3,Re**4]).T,y)
print("    exact 3-term fit dK = a R^2 + b R^3 + c R^4: a=%.4f b=%.5f c=%.6f ; c / (2pi*4pi/15 * <phi^2>/2) = %.2e"%(co[0],co[1],co[2],co[2]/(2*np.pi*4*np.pi/15*X[ic,ic]/2)))
# finite (m-dependent) part of <phi^2> on the infinite lattice
k=np.linspace(-np.pi,np.pi,121)[:-1]+np.pi/120; KX,KY,KZ=np.meshgrid(k,k,k,indexing='ij'); lam=4*(np.sin(KX/2)**2+np.sin(KY/2)**2+np.sin(KZ/2)**2)
ph=lambda mm: np.mean(1/(2*np.sqrt(lam+mm)))
print("    infinite-lattice <phi^2>: m2=0.25 %.4f, m2=0 %.4f, m-dependent part %.4f (fraction %.3f); box centre value %.4f"%(ph(.25),ph(0),ph(.25)-ph(0),(ph(.25)-ph(0))/ph(.25),X[ic,ic]))
print("    d<phi^2>/dm2 (infinite lattice) = %.4f  -> drho/dm2 'renormalised' scale ~ m-dependent part"%((ph(.26)-ph(.24))/0.02))
np.savez("/tmp/r4_%g.npz"%CLIP,C=C,dKa=dKa,dKb=dKb,interior=interior,Rl=Rl)
print("total %.0fs"%(time.time()-t0))
