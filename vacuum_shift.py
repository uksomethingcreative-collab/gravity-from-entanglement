"""The literature's obstacle (Casini-Galante-Myers 1601.00528; Speranza 1602.01380; Jacobson 1505.04753 section on non-conformal fields):
change the VACUUM by shifting m^2 everywhere and see how ball entanglement responds. Decompose dS/dm^2 (R) into
  area-like ~ R^2     -> absorbable as a shift of G (space's own entanglement eta changes)
  volume-weighted ~ R^4 -> absorbable as a shift of the cosmological constant (Lorentz-invariant vacuum energy)
  anything else       -> a genuine break of the balance.
Symmetric finite difference in m^2; balls centred mid-lattice, L = 20 to keep balls away from the walls."""
import numpy as np, time
from emergent import lap
L=20; c=L//2; Klap,idx=lap(L,3); n=L**3
coords=np.array(np.unravel_index(np.arange(n),(L,)*3)).T; r0=np.linalg.norm(coords-c,axis=1)
Rs=[1.5,2,2.5,3,3.5,4,4.5]
sets=[np.nonzero(r0<=R+1e-9)[0] for R in Rs]
def S_all(m2):
    w2,v=np.linalg.eigh(Klap+np.eye(n)*m2); w=np.sqrt(w2); X=(v/w)@v.T/2; P=(v*w)@v.T/2
    out=[]
    for s in sets:
        nu=np.sqrt(np.clip(np.linalg.eigvals(X[np.ix_(s,s)]@P[np.ix_(s,s)]).real,0.25,None)); nu=nu[nu>0.5+1e-12]
        out.append(np.sum((nu+.5)*np.log(nu+.5)-(nu-.5)*np.log(nu-.5)))
    return np.array(out), X
Reff=np.array([(3*len(s)/(4*np.pi))**(1/3) for s in sets])
for m2 in (0.25,1.0):
    t=time.time(); d=0.02
    Sp,_=S_all(m2+d); Sm,Xm=S_all(m2-d); dS=(Sp-Sm)/(2*d)
    # fits: area + volume-weighted (absorbable) vs adding a free power
    A=np.column_stack([Reff**2,Reff**4]); coef,res,_,_=np.linalg.lstsq(A,dS,rcond=None); fit=A@coef
    A3=np.column_stack([Reff**2,Reff**4,Reff**3]); coef3=np.linalg.lstsq(A3,dS,rcond=None)[0]
    print("m^2=%.2f (Compton length %.1f): dS/dm^2 by R_eff %s"%(m2,1/np.sqrt(m2),np.array2string(Reff,precision=2)))
    print("   values  %s"%np.array2string(dS,precision=3))
    print("   fit a R^2 + b R^4: a=%.4f b=%.2e, worst residual %.1f%% of the value"%(coef[0],coef[1],100*np.max(np.abs(fit-dS)/np.abs(dS))))
    print("   adding an R^3 term (not absorbable): coefficient %.2e vs a=%.3f (shift of a: %.4f)  (%.0fs)"%(coef3[2],coef3[0],coef3[0]-coef[0],time.time()-t),flush=True)
