# Claim 1: numerical check of dA|_V formula and Green identity for psi = a/|x-c| (regularised) and a smooth psi
import numpy as np
from scipy import integrate
R=1.3; a=0.7
def check(psi,lap,label):
    # surface integral over sphere radius R centred at 0, volume integral over ball (spherical coords, scipy)
    S=integrate.dblquad(lambda th,ph: psi(R*np.sin(th)*np.cos(ph),R*np.sin(th)*np.sin(ph),R*np.cos(th))*R*R*np.sin(th),0,2*np.pi,0,np.pi)[0]
    V=integrate.tplquad(lambda r,th,ph: psi(r*np.sin(th)*np.cos(ph),r*np.sin(th)*np.sin(ph),r*np.cos(th))*r*r*np.sin(th),0,2*np.pi,0,np.pi,0,R,epsabs=1e-7)[0]
    dA=2*S-6/R*V
    B=integrate.tplquad(lambda r,th,ph: 2*(R*R-r*r)/(2*R)*lap(r*np.sin(th)*np.cos(ph),r*np.sin(th)*np.sin(ph),r*np.cos(th))*r*r*np.sin(th),0,2*np.pi,0,np.pi,0,R,epsabs=1e-7)[0]
    print(label,"dA|_V =",dA," Int 2 beta lap psi =",B)
    return dA
# smooth: psi = exp(-|x-c|^2/(2s^2)) with c offset
c=np.array([0.3,0.1,0.0]); s=0.5
psi=lambda x,y,z: np.exp(-((x-c[0])**2+(y-c[1])**2+(z-c[2])**2)/(2*s*s))
lap=lambda x,y,z: psi(x,y,z)*(((x-c[0])**2+(y-c[1])**2+(z-c[2])**2)/s**4-3/s**2)
check(psi,lap,"gaussian:")
# point source along z axis at distance d (axisymmetric => exact 1D-ish integrals)
d=0.5
psi=lambda x,y,z: a/np.sqrt(x*x+y*y+(z-d)**2+1e-30)
S=integrate.quad(lambda th: 2*np.pi*R*R*np.sin(th)*a/np.sqrt(R*R+d*d-2*R*d*np.cos(th)),0,np.pi)[0]
V=integrate.dblquad(lambda th,r: 2*np.pi*r*r*np.sin(th)*a/np.sqrt(r*r+d*d-2*r*d*np.cos(th)),0,R,0,np.pi,epsabs=1e-9)[0]
print("point source: dA|_V =",2*S-6/R*V," claim -4 pi a (R^2-d^2)/R =",-4*np.pi*a*(R*R-d*d)/R)
