"""NOTE (referee): docstring coefficients below were drafts; correct values: I2 = 7 pi^4/45, s ~ 1 + (7pi^2/15) kappa T^2, e ~ 1 + (7pi^2/10) kappa T^2, R = 1 + (7pi^2/30) kappa T^2; cos band kappa=1/2 -> 7pi^2/60.
General result: with density of states g(eps) = (1/v)(1 + kappa eps^2 + ...) near the Fermi point (particle-hole symmetric),
  s = s0 [1 + (7 pi^2/30) kappa T^2],  e = e0 [1 + (7 pi^2/20) kappa T^2],  R = 6 s^2/(2 pi e) = 1 + (7 pi^2/60) kappa T^2.
(I2 = 7 pi^4/45, I0 = pi^2/3.) Cosine band: eps = sin p -> kappa = +1/2 -> 7 pi^2/120 ... times 2? check: here T = 1/beta and
the cos band gives coefficient 7 pi^2/60 = 1.1515 with kappa = 1/2 -> formula must be (7 pi^2/30) kappa. Verify numerically with
eps = sin p (kappa=+1/2, band flattens: slower than light away from k_F) and eps = sinh p (kappa=-1/2, faster than light)."""
import numpy as np
def R(b,disp,pmax):
    p=np.linspace(-pmax,pmax,800001); e=disp(p); f=1/(np.exp(np.clip(b*e,-700,700))+1); th=(e<0)
    sd=-(f*np.log(np.clip(f,1e-300,1))+(1-f)*np.log(np.clip(1-f,1e-300,1)))
    s=np.trapezoid(sd,p)/(2*np.pi); E=np.trapezoid(e*(f-th),p)/(2*np.pi); return 3*s*s/(np.pi*E)
for name,disp,pm,kap in (("sin p (lattice, subluminal)",np.sin,np.pi/2,0.5),("p (linear, Lorentz-invariant)",lambda p:p,40,0.0),("sinh p (superluminal)",np.sinh,8,-0.5)):
    print(name)
    for b in (10,20,40):
        r=R(b,disp,pm); print("   beta=%2d  R-1 = %+.3e   (7pi^2/30) kappa / b^2 = %+.3e"%(b,r-1,7*np.pi**2/30*kap/b**2))
