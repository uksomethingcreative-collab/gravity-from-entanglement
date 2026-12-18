"""Option 3, step 1: which precise reading of 'the whole settles back towards balance' produces gravity?
Rule A (maximise total entanglement): test whether flat space is a maximum of area entanglement at fixed volume.
  For a conformal perturbation psi of a ball (metric e^{2 psi}), dA|_V = 2 Int_S psi dA - (6/R) Int_B psi dV.
Rule B (conserve entanglement exactly): geometry responds to delta S_matter. Test with a coherent state (a classical field lump):
  its entanglement is exactly the vacuum's (Gaussian displacement), but its energy and modular energy are not."""
import numpy as np, sys
from scipy import integrate
# ---- Rule A
R=1.0
def dA_V(psi):
    sph=integrate.dblquad(lambda th,ph: psi(R*np.sin(th)*np.cos(ph),R*np.sin(th)*np.sin(ph),R*np.cos(th))*R*R*np.sin(th),0,2*np.pi,0,np.pi)[0]
    vol=integrate.tplquad(lambda r,th,ph: psi(r*np.sin(th)*np.cos(ph),r*np.sin(th)*np.sin(ph),r*np.cos(th))*r*r*np.sin(th),0,2*np.pi,0,np.pi,0,R)[0]
    return 2*sph-6/R*vol
for name,psi,lap in [("constant (rescaling)",lambda x,y,z:1.0,0),("x^2 (curves space, lap psi=2)",lambda x,y,z:x*x,2),
                     ("x^2+y^2+z^2 (lap psi=6)",lambda x,y,z:x*x+y*y+z*z,6),("-(x^2) (lap psi=-2)",lambda x,y,z:-x*x,-2)]:
    v=dA_V(psi); print("Rule A: psi = %-32s dA|_V = %+.4f  (= %.4f x lap psi x R^4)"%(name,v,v/lap if lap else 0))
print("  -> dA|_V = (8 pi/15) R^4 lap(psi): any lap(psi) > 0 (negative spatial curvature) raises area entanglement at fixed volume,")
print("     without limit and with no matter needed. Flat space is not a maximum: 'maximise entanglement' runs away.")
