# High-precision version (mpmath) to avoid e^{pi w/a} cancellation at large w/a
import mpmath as mp
mp.mp.dps=40
def G_num(w,a,d):
    w,a,d=mp.mpf(w),mp.mpf(a),mp.mpf(d)
    f=lambda x: mp.cos(w*x)/(4*mp.pi**2*((4/a**2)*mp.cosh(a*x/2)**2+d**2))
    v=2*mp.quad(f,mp.linspace(0,80/a,200))
    return mp.e**(mp.pi*w/a)*v
def G_tak(w,a,d):
    w,a,d=mp.mpf(w),mp.mpf(a),mp.mpf(d)
    b=1/(1-mp.e**(-2*mp.pi*w/a))
    if d==0: return w*b/(2*mp.pi)
    u=a*d/2
    return mp.sin(2*w/a*mp.asinh(u))*b/(2*mp.pi*d*mp.sqrt(1+u*u))
mx=0
for a in (0.5,1.0,2.0):
  for d in (0.0,0.2,1.0,3.0):
    for w in (-3,-1,-0.2,0.05,0.3,1,3,8):
      n=G_num(w,a,d); t=G_tak(w,a,d); r=abs(n-t)/max(abs(t),mp.mpf(1e-30)); mx=max(mx,r)
print("max rel err Takagi vs high-precision contour FT:", mp.nstr(mx,3))
