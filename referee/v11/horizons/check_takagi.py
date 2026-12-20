# Independent check of Takagi FT: G(w)=∫ e^{i w s} W(s-i eps) ds, contour shifted to Im s=-pi/a
import numpy as np
from scipy.integrate import quad
def G_num(w,a,d):
    # on s=x-i pi/a: W = 1/(4pi^2[(4/a^2)cosh^2(ax/2)+d^2]); G = e^{pi w/a} ∫ cos(wx) W dx
    f=lambda x: np.cos(w*x)/(4*np.pi**2*((4/a**2)*np.cosh(a*x/2)**2+d**2))
    L=60/a
    v,_=quad(f,-L,L,limit=800,points=[0])
    return np.exp(np.pi*w/a)*v
def G_tak(w,a,d):
    b=1/(-np.expm1(-2*np.pi*w/a))
    if d==0: return w*b/(2*np.pi)
    u=a*d/2
    return np.sin(2*w/a*np.arcsinh(u))*b/(2*np.pi*d*np.sqrt(1+u*u))
mx=0
for a in (0.5,1.0,2.0):
  for d in (0.0,0.2,1.0,3.0):
    for w in (-3,-1,-0.2,0.05,0.3,1,3,8):
      n=G_num(w,a,d); t=G_tak(w,a,d)
      mx=max(mx,abs(n-t)/max(abs(t),1e-12))
print("max rel err Takagi vs numeric contour FT:",mx)
# inertial limit a->0 of Gd
w,d=1.3,0.7; print("a->0:",G_tak(w,1e-4,d), np.sin(w*d)/(2*np.pi*d))
# Sp0 small-d vs exact, the claimed 1-3%
for a,d in ((0.5,0.2),(1,0.2),(2,0.2),(1,0.1),(1,0.4),(2,0.4)):
    u=a*d/2; ex=(a/(2*np.pi**2))*(1-np.arcsinh(u)/(u*np.sqrt(1+u*u))); ap=d**2*a**3/(12*np.pi**2)
    print(a,d,"exact/approx=",ex/ap)
