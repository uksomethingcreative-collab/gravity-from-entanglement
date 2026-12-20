"""Test 2: gravity from entanglement balance at every location, in one model, with nothing put in by hand on the matter side.
Lattice scalar field (Dirichlet 14^3, m^2 = 0.25). For EVERY site x0, a ball B of radius 3 (clipped at walls). Balance (Jacobson):
   delta A|_V(B)/(4G) + delta S_matter(B) = 0,   delta A|_V(B) = sum_B 2 beta_B lap psi,   delta S = delta<K_B> (first law, exact)
=> sum_{i in B} beta_B(i) (lap psi)_i = -2 G delta<K_B>, with delta<K_B> computed from the field's exact modular Hamiltonian.
Space takes the smoothest shape satisfying all balances. Inputs:
 (a) a one-particle excitation at the centre -> compare with Newton psi = G E / r (E = its energy);
 (b) a shift of the vacuum (m^2 -> m^2 + dm2 everywhere). Its delta S(B) contains an area-law piece (d eta * A_B, absorbed as a shift
     of G) and a remainder. Compare the remainder's psi with the psi vacuum energy WOULD produce if it gravitated like ordinary
     energy: lap psi = -4 pi G d rho_vac, d rho_vac/dm2 = <phi^2>/2 per site."""
import numpy as np, time
L=14; c=L//2; n=L**3; m2=0.25; G=1.0; RADII=(2,3,4)
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
Klap=np.zeros((n,n)); Klap[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); Klap[a,b]=-1; Klap[b,a]=-1
def vac(mm):
    w2,v=np.linalg.eigh(Klap+np.eye(n)*mm); w=np.sqrt(w2); return w,v,(v/w)@v.T/2,(v*w)@v.T/2
t0=time.time(); w,v,X,P=vac(m2)
# (a) particle
ic=idx[c,c,c]; f=v[ic,:]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
dXa=2*np.outer(g,g); dPa=2*np.outer(h,h); Ea=np.sum(w*f**2)
# (b) vacuum shift, first order by symmetric difference
d=0.01; _,_,Xp,Pp=vac(m2+d); _,_,Xm,Pm=vac(m2-d); dXb=(Xp-Xm)/(2*d); dPb=(Pp-Pm)/(2*d)
print("setup %.0fs; particle energy E = %.3f"%(time.time()-t0,Ea),flush=True)
rows=[]; dKa=[]; dKb=[]; areas=[]
import itertools
for R,x0 in itertools.product(RADII,xyz):
    r=np.linalg.norm(xyz-x0,axis=1); s=np.nonzero(r<=R+1e-9)[0]
    Reff=(3*len(s)/(4*np.pi))**(1/3); beta=np.zeros(n); beta[s]=(Reff**2-r[s]**2)/(2*Reff)
    Xb=X[np.ix_(s,s)]; Pb=P[np.ix_(s,s)]; ex,Ux=np.linalg.eigh(Xb); Xh=(Ux*np.sqrt(ex))@Ux.T; Xmh=(Ux/np.sqrt(ex))@Ux.T
    nu2,U=np.linalg.eigh(Xh@Pb@Xh); nu=np.sqrt(np.clip(nu2,0.25+1e-14,None)); eps=np.log((nu+.5)/(nu-.5))
    Qinv=np.sqrt(nu)[:,None]*U.T@Xmh; Q=Xh@U/np.sqrt(nu); Hx=Qinv.T@np.diag(eps)@Qinv; Hp=Q@np.diag(eps)@Q.T
    ix=np.ix_(s,s)
    dKa.append(0.5*(np.sum(Hx*dXa[ix])+np.sum(Hp*dPa[ix]))); dKb.append(0.5*(np.sum(Hx*dXb[ix])+np.sum(Hp*dPb[ix])))
    rows.append(beta); areas.append(4*np.pi*Reff**2)
C=np.array(rows); dKa=np.array(dKa); dKb=np.array(dKb); areas=np.array(areas)
print("balances computed %.0fs"%(time.time()-t0),flush=True)
Kinv=np.linalg.inv(Klap); CtC=C.T@C; LAM=1e-3
def shape(target,lam=None):  # regularised: min |C u - target|^2 + lam * scale * u^T Kinv u ; u = lap psi ; psi = -Kinv u
    lam=LAM if lam is None else lam; sc=np.trace(CtC)/np.trace(Kinv)
    u=np.linalg.solve(CtC+lam*sc*Kinv,C.T@target); return -Kinv@u
rs=np.arange(1,6)
def prof(p): return np.array([p[idx[c+r,c,c]] for r in rs])
psi_a=shape(-2*G*dKa); pa=prof(psi_a)
for lam in (1e-4,1e-3,1e-2):
    p=prof(shape(-2*G*dKa,lam)); print("   smoothness weight %.0e: psi*r/(G E) at r=1..5:"%lam,np.round(p*rs/(G*Ea),3))
newt=prof(Kinv@(4*np.pi*G*Ea*np.eye(n)[ic]))      # lattice Newton for a point energy E in the same box
print("(a) particle: psi(r)/psi_Newton(r) at r=1..5:",np.round(pa/newt,3)," psi*r/(G E):",np.round(pa*rs/(G*Ea),3))
# (b) split off the area-law piece using interior balls (unclipped), absorb it as a G shift
Rs_rows=np.repeat(RADII,n); X0=np.tile(xyz,(len(RADII),1))
interior=np.array([np.all(x0-R>=0) and np.all(x0+R<=L-1) for R,x0 in zip(Rs_rows,X0)])
deta=np.sum(dKb[interior]*areas[interior])/np.sum(areas[interior]**2)
rem=dKb-deta*areas
print("(b) vacuum shift: delta S per ball = %.4f (interior mean); area-law part d eta = %.5f per unit area per unit dm2 -> absorbed as G shift"%(dKb[interior].mean(),deta))
print("    remainder after area part: interior mean %.2e, rms %.2e (%.1f%% of the area part)"%(rem[interior].mean(),rem[interior].std(),100*np.abs(rem[interior]).mean()/np.abs(deta*areas[interior]).mean()))
psi_b=shape(-2*G*rem); pb=prof(psi_b)
drho=0.5*np.diag(dXb*0+X)      # d rho_vac / d m2 = <phi^2>/2 per site (Feynman-Hellmann)
psi_grav=Kinv@(4*np.pi*G*drho)  # if vacuum energy gravitated like ordinary energy
pg=prof(psi_grav)
print("    psi from the balance (per unit dm2) at r=1..5:",np.array2string(pb,precision=4))
print("    psi IF vacuum energy gravitated:              ",np.array2string(pg,precision=4))
print("    ratio balance/gravitating at the centre: %.2e"%(psi_b[ic]/psi_grav[ic]))
for lam in (1e-4,1e-2):
    print("    smoothness weight %.0e: ratio at centre %.2e"%(lam,shape(-2*G*rem,lam)[ic]/psi_grav[ic]))
print("total %.0fs"%(time.time()-t0))
