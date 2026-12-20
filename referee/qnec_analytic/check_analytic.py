"""Referee check for qnec/analytic: independent derivation + alternative T_kk definitions + bosons + Lorentz-invariant analogue.
Chiral right movers, g(eps) = dp/deps = 1 + kappa eps^2 (v = 1). Thermodynamic identity used throughout:
  P = T s - e (mu = 0). If P = a T^2 (1 + b T^2), then s = P', e = T P' - P and 6 s^2/(2 pi e) = 1 + b T^2 exactly to this order
  (a = pi/12). So R - 1 = relative T^2 correction of the chiral pressure (free energy)."""
import numpy as np, sympy as sp
from scipy.integrate import quad

x, k, T = sp.symbols('x kappa T', positive=True)
# --- (1) exact moments, sympy
fF = 1/(sp.exp(x)+1); nB = 1/(sp.exp(x)-1)
# closed forms: int_0^inf x^n/(e^x+1) = (1-2^-n) n! zeta(n+1); int_0^inf x^n/(e^x-1) = n! zeta(n+1); checked numerically below
JF = lambda n: (1-sp.Rational(1, 2**n))*sp.factorial(n)*sp.zeta(n+1); JB = lambda n: sp.factorial(n)*sp.zeta(n+1)
J1F, J3F, J1B, J3B = JF(1), JF(3), JB(1), JB(3)
for lab, ex, fn in (("int x^3 f", J3F, lambda t: t**3/(np.exp(t)+1)), ("int x^3 n", J3B, lambda t: t**3/np.expm1(t))):
    print(lab, ex, "=", float(ex), " numeric", quad(fn, 1e-12, 200)[0])
print("fermion int x f =", J1F, " int x^3 f =", J3F, "   boson int x n =", J1B, " int x^3 n =", J3B)
# sigma moments over the full line for fermions: int x^m sigma = 2 (m+2)/(m+1) int_0^inf x^(m+1) f
sig = lambda t: np.log1p(np.exp(-abs(t)))+abs(t)*np.exp(-abs(t))/(1+np.exp(-abs(t)))
I0n = quad(sig, -80, 80, limit=400)[0]; I2n = quad(lambda t: t*t*sig(t), -80, 80, limit=400)[0]
print("I0 = %.10f vs pi^2/3 = %.10f ; I2 = %.10f vs 7pi^4/45 = %.10f" % (I0n, np.pi**2/3, I2n, 7*np.pi**4/45))

def chiral_coeffs(J1, J3, two_sided):
    # entropy coefficient: s = (1/2pi)(1/beta)[I0 + kappa T^2 I2], I_m = c (m+2)/(m+1) J_{m+1}; c = 2 (fermion, both sides) or 1 (boson, p>0)
    c = 2 if two_sided else 1
    I0, I2 = c*2*J1, c*sp.Rational(4, 3)*J3
    a_s = sp.simplify(I2/I0); a_e = sp.simplify(J3/J1)          # e = (c/2pi) int_0 eps g f ; relative coefficients
    a_P = sp.simplify(2*a_s - a_e)                              # R - 1 = 2 a_s - a_e
    # momentum density Pi = (c/2pi) int_0 p(eps) g f deps with p = eps + kappa eps^3/3 -> coefficient (1 + 1/3) J3/J1
    a_Pi = sp.simplify(sp.Rational(4, 3)*J3/J1)
    return a_s, a_e, a_P, a_Pi
for name, J1, J3, ts in (("fermion", J1F, J3F, True), ("boson", J1B, J3B, False)):
    a_s, a_e, a_R, a_Pi = chiral_coeffs(J1, J3, ts)
    print(f"{name}: s rel coeff {a_s}*kappa T^2, e rel coeff {a_e}*kappa T^2, R-1 = {a_R}*kappa T^2 = {float(a_R):.5f} kappa T^2")
    # alternative T_kk definitions (all = e0 in the CFT limit):
    #  e        : energy density                           -> R-1 = 2a_s - a_e
    #  j_E      : energy current = (1/2pi) int eps (f-theta) deps, g-independent -> R-1 = 2a_s
    #  (e+P)/2  : = Ts/2 (enthalpy / ideal-fluid T_kk)     -> R-1 = a_s
    #  Pi       : crystal-momentum density (rel. k_F)      -> R-1 = 2a_s - a_Pi
    #  (e+Pi)/2 :                                          -> R-1 = 2a_s - (a_e+a_Pi)/2
    for lab, val in (("e", 2*a_s-a_e), ("j_E", 2*a_s), ("Ts/2", a_s), ("Pi", 2*a_s-a_Pi), ("(e+Pi)/2", 2*a_s-(a_e+a_Pi)/2)):
        print(f"    T_kk = {lab:9s}: R-1 = {sp.nsimplify(sp.simplify(val))} kappa T^2  ({float(val):+.4f})")

# --- numerics on exact dispersions, all T_kk definitions, and wide T range
def thermo(beta, disp, dv, pmax, n=1600001):
    p = np.linspace(-pmax, pmax, n); e = disp(p); f = 1/(np.exp(np.clip(beta*e, -700, 700))+1); th = (e < 0).astype(float)
    sd = -(f*np.log(np.clip(f, 1e-300, 1))+(1-f)*np.log(np.clip(1-f, 1e-300, 1)))
    I = lambda y: np.trapezoid(y, p)/(2*np.pi)
    return I(sd), I(e*(f-th)), I(e*dv(p)*(f-th)), I(p*(f-th))
print("\nexact numerics: R for several T_kk definitions (chiral, L >> beta)")
for name, disp, dv, pm in (("sin p (cos band)", np.sin, np.cos, np.pi/2), ("sinh p", np.sinh, np.cosh, 9.0)):
    for b in (0.5, 1, 2, 5, 10, 20, 40):
        s, e, j, Pi = thermo(b, disp, dv, pm); P = s/b - e
        r = lambda t: 3*s*s/(np.pi*t)
        print("%-17s beta=%5.1f  R[e]=%.6f  R[j_E]=%.6f  R[Ts/2]=%.6f  R[Pi]=%.6f  R[(e+Pi)/2]=%.6f   (R[e]-1)*b^2=%.4f"
              % (name, b, r(e), r(j), r(s/b/2), r(Pi), r((e+Pi)/2), (r(e)-1)*b*b))
print("predictions (7pi^2/30)*0.5 = %.4f ; Pi-definition leading term vanishes -> check O(T^4)" % (7*np.pi**2/60))

# --- bosons: chiral lattice phonon eps = 2 sin(p/2) (kappa = +1/4 since dp/deps = 1/cos(p/2) = 1 + eps^2/8 ... check)
def bos(beta, disp, pmax):
    def sd(p):
        nb = 1/np.expm1(beta*disp(p)); return (1+nb)*np.log1p(nb)-nb*np.log(nb) if nb > 0 else 0.0
    s = quad(sd, 0, pmax, limit=500, epsabs=1e-15, epsrel=1e-13)[0]; e = quad(lambda p: disp(p)/np.expm1(beta*disp(p)), 0, pmax, limit=500, epsabs=1e-15, epsrel=1e-13)[0]
    return s/(2*np.pi), e/(2*np.pi)
print("\nchiral bosons, eps = 2 sin(p/2): dp/deps = 1/sqrt(1-eps^2/4) -> kappa = 1/8 ; predicted R-1 = (2pi^2/15)(1/8) T^2 = %.4f T^2" % (2*np.pi**2/15/8))
for b in (5, 10, 20, 40):
    s, e = bos(b, lambda p: 2*np.sin(p/2), np.pi); R = 3*s*s/(np.pi*e); print("   beta=%3d  R-1=%+.4e  (R-1) b^2 = %.4f" % (b, R-1, (R-1)*b*b))

# --- Lorentz-invariant analogue: massless Dirac (c_IR = 1) + massive Dirac (mass m = 1), full thermal state at rest.
# For a boost-invariant thermal state and L >> beta: S' = s, T_kk = e + P = T s, so (6/c) S'^2/(2 pi T_kk) = 3 s/(c pi T) = c_eff(T)/c.
def s_massive(beta, m=1.0):
    # Dirac fermion (particle + antiparticle, 1 spin state in 1+1D): s = 2 * int dp/2pi sigma(beta E)
    g = lambda p: sig(beta*np.sqrt(p*p+m*m)); return 2*quad(g, -np.inf, np.inf, limit=400)[0]/(2*np.pi)
print("\nLorentz-invariant: massless Dirac + massive Dirac(m=1). Ratio with c = c_IR = 1 (should be <= 1 if the 6/c QNEC applied with c_IR):")
for b in (0.5, 1, 2, 5, 20):
    s = np.pi/(3*b) + s_massive(b)   # massless Dirac: s = pi c T/3 with c = 1
    print("   beta=%4.1f  R(c_IR=1) = %.4f   R(c_UV=2) = %.4f" % (b, 3*s*b/np.pi, 3*s*b/(2*np.pi)))
