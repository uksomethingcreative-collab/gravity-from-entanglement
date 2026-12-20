import numpy as np
G=6.674e-11; c=2.998e8; hbar=1.0546e-34; mP=np.sqrt(hbar*c/G); g=9.81
def small(m,d,a): return (m/mP)**2*d**2*(a/c**2)**3*c/(6*np.pi)
def exact(m,d,a):  # (g^2 m^2/2) Sp0 restored: (m/mP)^2 (a/c)/pi * (1 - asinh u/(u sqrt(1+u^2))), u = a d/(2c^2)
    u=a*d/(2*c**2); return (m/mP)**2*(a/c)/np.pi*(1-np.arcsinh(u)/(u*np.sqrt(1+u*u))), 2*u
for lab,m,d,a in (("BMV 1e-14 kg, 250 um, g",1e-14,250e-6,g),("1 ug,1mm,1e12 g",1e-9,1e-3,1e12*g),("mP,1mm,1e20 g",mP,1e-3,1e20*g)):
    e,ad=exact(m,d,a); print(lab," small-d %.2e  exact %.2e  a d/c^2 = %.3g"%(small(m,d,a),e,ad))
