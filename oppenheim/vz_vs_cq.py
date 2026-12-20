"""Corner 2: is Verlinde-Zurek-sized spacetime jitter compatible with Oppenheim's classical-quantum (CQ) trade-off, and what
would it mean for the bead (BMV) experiment?  Order-of-magnitude, assumptions explicit.

Minimal CQ model: Tilloy-Diosi / Diosi-Penrose kernel. Oppenheim's group calls it minimal decoherence; it sits on the trade-off.
  potential noise   E[dPhi(x,t) dPhi(y,s)] = hbar G / |x-y| * delta(t-s)
      -> strain-like PSD of Phi/c^2 averaged over a size L:  S_TD(L) ~ 2 hbar G / (c^4 L)   [1/Hz]
  decoherence of a mass superposition:  Gamma_DP = E_G / hbar,
      E_G = 2 (U_self - U_cross); homogeneous sphere: U_self = 6/5 G M^2/R, U_cross = G M^2/d (d >= 2R)
Trade-off (4 D2 >= D0^-1, kernel-wise): extra classical noise above the minimum lowers the forced decoherence in proportion:
  Gamma_forced ~ Gamma_DP * (S_TD / S_noise)   (for the same modes).
Verlinde-Zurek (VZ) jitter: (dL/L)^2 ~ alpha l_p / L over a time L/c  ->  S_VZ(L) ~ alpha l_p L / c / L^2 * (L/c)... = alpha l_p/c [1/Hz]
  (white below c/L; peak printed value sqrt(S_h) ~ sqrt(alpha) 2.6e-23 /sqrt(Hz) for interferometers, prefactor unverified)."""
import numpy as np
hbar=1.0546e-34; G=6.674e-11; c=2.998e8; lp=np.sqrt(8*np.pi*G*hbar/c**3)
def S_TD(L): return 2*hbar*G/(c**4*L)
def S_VZ(L,alpha=1.0): return alpha*lp/c
print("Strain-like noise PSD (1/Hz) at scale L:")
print("   scale                        minimal CQ (TD/DP)   VZ alpha=1     ratio TD/VZ")
for name,L in (("LIGO arm 4 km",4e3),("Holometer 40 m",40),("GQuEST 5 m",5),("BMV separation 250 um",250e-6),("BMV bead size 1 um",1e-6)):
    print("   %-26s   %.1e            %.1e        %.0e"%(name,S_TD(L),S_VZ(L),S_TD(L)/S_VZ(L)))
# DP decoherence for a BMV bead (diamond, homogeneous sphere)
M=1e-14; rho=3500; R=(3*M/(4*np.pi*rho))**(1/3); d=250e-6
EG=2*(6/5*G*M**2/R - G*M**2/d); Gdp=EG/hbar
print("\nBMV bead: M = %.0e kg, radius %.2f um, separation %.0f um"%(M,R*1e6,d*1e6))
print("   minimal CQ (DP, smearing = bead size): decoherence %.0f /s -> coherence time %.1f ms (BMV needs ~2.5 s)"%(Gdp,1e3/Gdp))
print("   (DP with atomic-scale smearing R0 ~ 1e-10 m, allowed by Gran Sasso, is larger still)")
for L in (250e-6,1e-6):
    r=S_TD(L)/S_VZ(L)
    print("   if VZ-sized jitter is CQ's classical noise (matching at scale %.0e m): forced decoherence ~ %.0e /s"%(L,Gdp*r))
print("\nReading: minimal CQ gravity predicts BMV fails by losing coherence (~%d ms), with no entanglement anyway."%(1e3/Gdp))
print("CQ gravity WITH VZ-sized jitter (far above its minimum noise) is allowed by the trade-off to have negligible decoherence:")
print("then BMV keeps coherence but shows no entanglement, and the jitter is the visible sign (GQuEST-type).")
