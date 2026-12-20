"""Referee checks for oppenheim/vz_vs_cq.py. Order of magnitude, SI units."""
import numpy as np
hbar=1.0546e-34; G=6.674e-11; c=2.998e8
lp_red=np.sqrt(8*np.pi*G*hbar/c**3); lp=np.sqrt(G*hbar/c**3)
M=1e-14; rho=3500; R=(3*M/(4*np.pi*rho))**(1/3); d=250e-6
# 1. DP conventions
Ediff=6/5*G*M**2/R - G*M**2/d          # (G/2) int int (rhoL-rhoR)(rhoL-rhoR)/r
print("1. DP rate, Diosi master eq (G/2hbar) / TD kappa=2 total :  %.0f /s"%(Ediff/hbar))
print("   DP rate, Penrose E_G=G*intint drho drho/r, tau=hbar/E_G: %.0f /s  (script)"%(2*Ediff/hbar))
# TD kappa=2: E[drho drho] = -(1/(4 pi kappa G)) lap delta -> E[dPhi dPhi] = hbar G/(kappa r)
for kap in (1,2): print("   TD feedback potential noise with kappa=%d: hbar G/(%d |x-y|)"%(kap,kap))
# granular correction for R0 = 0.54 A (Gran Sasso bound)
mC=12*1.6605e-27; N=M/mC; R0=0.54e-10
print("   granular self-term N G m^2/R0 = %.1e J vs smooth %.1e J (ratio %.0e): 'larger still' is negligible"%(N*G*mC**2/R0,Ediff,N*G*mC**2/R0/Ediff))
# 2. S_TD/S_VZ is just ~ l_p/L
S_TD=lambda L,k=1: 2*hbar*G/(k*c**4*L); S_VZ=lp_red/c
for L in (4e3,5,250e-6): print("2. L=%-8g ratio %.1e ; lp_red/L = %.1e"%(L,S_TD(L)/S_VZ,lp_red/L))
# 3. VZ normalisation vs Li-Lee-Chen-Zurek printed peak
print("3. script S_VZ=%.1e /Hz ; LLCZ printed peak (2.62e-23)^2=%.1e ; script/peak=%.0f"%(S_VZ,2.62e-23**2,S_VZ/2.62e-23**2))
f=1.0; L=250e-6; x=2*np.pi*f*L/c
print("   mode suppression at f=1 Hz, L=250 um: (wL/c)^2=%.1e (no IR cut), (wL/c)^4=%.1e (IR cut)"%(x**2,x**4))
print("   VZ at BMV modes: %.1e or %.1e vs S_TD(250um)=%.1e"%(S_VZ*x**2,S_VZ*x**4,S_TD(L)))
# 4. if VZ-sized noise were potential noise at the bead: dephasing and acceleration noise
S_Phi=S_VZ*c**4                       # one-sided, (m^2/s^2)^2/Hz
Gam=M**2*S_Phi/(2*hbar**2)            # arms uncorrelated
print("4. dephasing of bead by VZ-sized Phi noise: %.0e /s  (same formula with S_TD gives %.0f /s = DP order: check)"
      %(Gam,M**2*S_TD(R)*c**4/(2*hbar**2)))
for ell in (1e-3,1.0): print("   acceleration ASD at smoothing %g m: %.0e m/s^2/rtHz (LISA Pathfinder ~1e-15)"%(ell,np.sqrt(S_Phi)/ell))
print("   CQ diffusion window (Janse et al.): 1e-35..1e-24 = 11 orders; claimed excess over minimal: 30-39 orders")
