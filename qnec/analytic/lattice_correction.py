"""NOTE (referee): docstring coefficients below were drafts; correct values: I2 = 7 pi^4/45, s ~ 1 + (7pi^2/15) kappa T^2, e ~ 1 + (7pi^2/10) kappa T^2, R = 1 + (7pi^2/30) kappa T^2; cos band kappa=1/2 -> 7pi^2/60.
Lattice correction to QNEC saturation for the chiral thermal state of the free-fermion chain (eps = -cos k, v_F = 1, c = 1).
For an interval L >> beta, S_R(L) = s L + const, so S' = s, S'' -> 0 and the QNEC ratio is R = 6 s^2 / (2 pi e) = 3 s^2/(pi e),
s, e = entropy and energy density of the right movers (vacuum-subtracted energy). Continuum: s = pi/(6 beta), e = pi/(12 beta^2), R = 1.
Lattice: right movers near k_F, p = k - pi/2, eps = sin p, density of states dp/d eps = 1/sqrt(1 - eps^2) = 1 + eps^2/2 + ...
Sommerfeld:  e = (1/2pi)[ pi^2/(6 b^2) + (1/2) * 2 * int_0^inf eps^3 f d eps ] = pi/(12 b^2) [1 + 7 pi^2/(20 b^2) + ...]
             s = (1/2pi)(1/b)[ I0 + I2/(2 b^2) + ... ],  I0 = int sigma(x) dx = pi^2/3,  I2 = int x^2 sigma(x) dx
  R = 1 + (2 * I2/(2 I0) - 7 pi^2/20)/b^2 + ...  (to be evaluated; sympy for I2)."""
import numpy as np, sympy as sp
from scipy.integrate import quad
x=sp.symbols('x',real=True)
sig=lambda t: np.log1p(np.exp(-abs(t)))+abs(t)/(np.exp(abs(t))+1)     # mixing entropy of f(t)=1/(e^t+1), stable form
I0=quad(sig,-60,60,limit=200)[0]; I2=quad(lambda t:t*t*sig(t),-60,60,limit=200)[0]; I4=quad(lambda t:t**4*sig(t),-60,60,limit=400)[0]
print("I0 = %.10f (pi^2/3 = %.10f)   I2 = %.10f (7 pi^4/30 = %.10f)"%(I0,np.pi**2/3,I2,7*np.pi**4/30))
c_s=I2/(2*I0); c_e=7*np.pi**2/20
coef=2*c_s-c_e
print("s = pi/(6b) [1 + %.4f/b^2], e = pi/(12 b^2) [1 + %.4f/b^2]  ->  R = 1 + %.4f / b^2  (closed form: %s)"%(c_s,c_e,coef,"7 pi^2/20" if abs(coef-7*np.pi**2/20)<1e-8 else "?"))
# exact lattice thermodynamics (no expansion), for comparison
def exact(b):
    p=np.linspace(-np.pi/2,np.pi/2,400001); e=np.sin(p); f=1/(np.exp(np.clip(b*e,-700,700))+1); th=(e<0).astype(float)
    z=np.clip(f,1e-300,1); w=np.clip(1-f,1e-300,1); sd=-(f*np.log(z)+(1-f)*np.log(w))
    s=np.trapezoid(sd,p)/(2*np.pi); E=np.trapezoid(e*(f-th),p)/(2*np.pi); return 3*s*s/(np.pi*E)
for b in (10,20,40,80):
    print("beta=%3d  exact lattice R (L >> beta) = %.6f   expansion 1 + %.3f/b^2 = %.6f"%(b,exact(b),coef,1+coef/b**2))
print("referee's finite-L measurement (check_thermal.py, L ~ 3 beta, interval minus half vacuum): 1.013 / 1.003 / 1.0007 at beta 10/20/40")
