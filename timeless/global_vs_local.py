"""Test 1: can ONE global balance produce local gravity, or does gravity need balance everywhere?
Balance for a ball B (entanglement equilibrium, Jacobson 1505.04753; option 2b/3 of this repo): delta A|_V(B) = -4G * 2 pi delta<K_B>,
which for a conformal factor psi is  sum_{i in B} beta_B(i) * (lap psi + 4 pi G rho)_i = 0,   beta_B = (R^2 - |x-x0|^2)/(2R)
(checked analytically: delta A|_V = Int 2 beta lap psi dV). Point energy at the centre, G = 1, Dirichlet box.
Space takes its smoothest shape (minimum gradient energy) consistent with whichever balances are imposed:
   minimise u^T K^{-1} u  subject to  C (u + s) = 0,   u = lap psi = -K psi,  s = 4 pi G rho.
Families: the whole box only; then all balls with radius >= Rmin centred on every site (clipped at the walls), Rmin = 6..1."""
import numpy as np, time
L=15; c=L//2; n=L**3
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
K=np.zeros((n,n)); K[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); K[a,b]=-1; K[b,a]=-1
Kinv=np.linalg.inv(K)
s=np.zeros(n); s[idx[c,c,c]]=4*np.pi*1.0
def row(x0,R):
    r=np.linalg.norm(xyz-x0,axis=1); m=r<=R+1e-9; v=np.zeros(n); v[m]=(R*R-r[m]**2)/(2*R); return v
def solve(rows):
    C=np.array(rows); M=C@K@C.T
    u=-K@C.T@np.linalg.lstsq(M,C@s,rcond=1e-10)[0]
    return -Kinv@u
exact=Kinv@s                                  # balance everywhere (Poisson): lap psi = -4 pi rho
rs=np.arange(1,7)
def prof(psi): return np.array([psi[idx[c+r,c,c]] for r in rs])
pe=prof(exact)
print("Poisson (balance at every point): psi(r) r =",np.round(pe*rs,3)," local slopes",np.round(np.diff(np.log(pe))/np.diff(np.log(rs)),2))
fams=[("whole box only (1 balance)",[(np.array([c,c,c]),c)])]
for Rmin in (6,5,4,3,2,1):
    rows=[]
    for R in range(Rmin,c+1):
        for x0 in xyz:
            rows.append((x0,R))           # every centre; balls clipped at the walls
    fams.append(("all balls radius >= %d (%d balances)"%(Rmin,len(rows)),rows))
for name,fam in fams:
    t=time.time(); psi=solve([row(x0,R) for x0,R in fam]); p=prof(psi)
    with np.errstate(divide='ignore',invalid='ignore'): sl=np.diff(np.log(np.abs(p)))/np.diff(np.log(rs))
    print("%-38s psi(r)/psi_Poisson(r): %s | local slopes %s (%.0fs)"%(name,np.array2string(p/pe,precision=2),np.array2string(sl,precision=2),time.time()-t),flush=True)
