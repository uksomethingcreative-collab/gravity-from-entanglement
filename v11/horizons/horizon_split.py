"""Horizons and branch splitting (Danielson-Satishchandran-Wald, in Rindler form). A mass m held in a superposition of two places
separated by d (transverse), coupled to a massless scalar (g^2 = 4 pi G, hbar = c = 1; the scalar charge analogue).
Decoherence from the field after holding the superposition for proper time T with smooth on/off ramps:
    D(T) = (g^2 m^2 / 2) * integral domega/(2 pi) |s~(omega)|^2 Sp(omega),   Sp = 2 (G0(omega) - Gd(omega)),
G0, Gd = Fourier transforms of the field's two-point function along the worldline(s), same point / separated by d.
  inertial:      G0 = omega theta(omega)/2pi,  Gd = sin(omega d) theta(omega)/(2 pi d)
  accelerated a: G0 = omega/(2pi (1 - e^{-2 pi omega/a})),
                 Gd = sin((2 omega/a) asinh(a d/2)) / (2 pi d sqrt(1 + a^2 d^2/4) (1 - e^{-2 pi omega/a}))
                 (Takagi; the horizon makes the field look thermal at T_U = a/2pi, so Sp(0) != 0)
Prediction: inertial D(T) saturates (only switching radiation; slow ramps -> reversible);
accelerated D(T) ~ Gamma T with Gamma = (g^2 m^2/2) Sp(0) -> G m^2 d^2 a^3/(6 pi) for a d << 1 (same d^2 a^3 scaling as DSW)."""
import numpy as np
def Sp(om,a,d):
    om=np.asarray(om,float)
    if a==0:
        return np.where(om>0, 2*(om/(2*np.pi)-np.sin(om*d)/(2*np.pi*d)),0.0)
    u=a*d/2; bose=1/(-np.expm1(-2*np.pi*om/a))
    return 2*bose*(om/(2*np.pi)-np.sin(2*om/a*np.arcsinh(u))/(2*np.pi*d*np.sqrt(1+u*u)))
def Sp0(a,d):
    u=a*d/2; return (a/(2*np.pi**2))*(1-np.arcsinh(u)/(u*np.sqrt(1+u*u)))
def stilde(om,T,r):   # plateau T with sin^2 ramps of length r: FT of s(t)
    t=np.linspace(0,T+2*r,int(40*(T+2*r))+1)
    s=np.where(t<r,np.sin(np.pi*t/(2*r))**2,np.where(t>T+r,np.sin(np.pi*(T+2*r-t)/(2*r))**2,1.0))
    out=np.empty(len(om),complex)
    for i in range(0,len(om),400): out[i:i+400]=np.trapezoid(s[None,:]*np.exp(1j*om[i:i+400,None]*t[None,:]),t,axis=1)
    return out
G=1.0; m=1.0; g2=4*np.pi*G
def D(T,a,d,r=2.0):
    om=np.concatenate([-np.logspace(1.3,-4,900),np.logspace(-4,1.3,900)]); om.sort()
    st=stilde(om,T,r); f=np.abs(st)**2*Sp(om,a,d)
    o=np.nan_to_num(f)
    return g2*m**2/2*np.trapezoid(o,om)/(2*np.pi)
d=0.2
print("check Sp(0): numeric limit %.6e, formula %.6e, small-d form d^2 a^3/(12 pi^2) = %.6e"%(Sp(np.array([1e-7]),1.0,d)[0],Sp0(1.0,d),d**2/(12*np.pi**2)))
print("D(T)/(G m^2), d = %.1f, ramps r = 2:"%d)
print("   T  | inertial | accelerated a=1 | Gamma*T prediction")
Gam=g2*m**2/2*Sp0(1.0,d)
for T in (5,10,20,40,80):
    print("%5d | %.3e | %.3e | %.3e"%(T,D(T,0,d),D(T,1.0,d),Gam*T),flush=True)
print("scaling of the rate Gamma with a and d (predict d^2 a^3):")
for a,dd in ((0.5,0.2),(1.0,0.2),(2.0,0.2),(1.0,0.1),(1.0,0.4)):
    print("   a=%.1f d=%.1f  Gamma/(G m^2) = %.3e   d^2 a^3/(6 pi) = %.3e"%(a,dd,g2/2*Sp0(a,dd),dd**2*a**3/(6*np.pi)))
