"""Referee check: (a) dependence of the sudden-limit ratio on hold time H; (b) slow-ramp tail exponents vs ramp shape,
box size, and in the continuum (angular-averaged, Gaussian UV form factor exp(-k^2 a^2), hold time averaged so |1-e^{iwT}|^2 -> 2)."""
import numpy as np
from scipy.integrate import quad
# ramp spectra J(x), x = omega*tau, for s' normalised to unit integral on [0,1]
xs=np.linspace(0,4000,400001)
def Jtab(prof):
    t=np.linspace(0,1,4001); f=prof(t); f/=np.trapezoid(f,t)
    # J(x)=int f(t) e^{ixt} dt, tabulate on coarse grid then interpolate (smooth)
    xg=np.linspace(0,600,60001); J=np.array([np.trapezoid(f*np.exp(1j*x*t),t) for x in xg[::50]])
    return xg[::50],J
J_sin2=lambda x: (np.pi**2/2)*(1+np.exp(1j*x))/(np.pi**2-x**2+1e-300)
xg,Jt=Jtab(lambda t: np.sin(np.pi*t)**4)
def J_sin4(x):
    x=np.asarray(x,float); out=np.interp(np.minimum(x,xg[-1]),xg,np.abs(Jt)); return np.where(x>xg[-1],0,out)
absJ={'sin2':lambda x: np.abs(J_sin2(np.where(np.abs(np.abs(x)-np.pi)<1e-9,np.pi+1e-6,x))),'sin4':J_sin4}

print("(a) lattice L=64, d=8, sudden ramp (J=1): D_dyn/D_static = <|1-e^{iwT}|^2>_w vs hold T")
L=64;k=2*np.pi*np.fft.fftfreq(L);kx,ky,kz=np.meshgrid(k,k,k,indexing='ij')
om=np.sqrt(4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2)).ravel()
dr=(2*(1-np.cos(kx*8))).ravel(); m=om>0; w=dr[m]/om[m]**3; o=om[m]
for T in (2,4,8,16,50,200,200.1,400,1000):
    print("   T=%7.1f  ratio=%.3f"%(T,np.sum(w*np.abs(1-np.exp(1j*o*T))**2)/np.sum(w)))
print("   -> 2 is just 2 x (one sudden jump radiates D_static) with incoherent phases; T<~d gives less (jumps cancel).")

def lattice_tail(L,shape,recoil,taus,H=None):
    k=2*np.pi*np.fft.fftfreq(L);kx,ky,kz=np.meshgrid(k,k,k,indexing='ij')
    om=np.sqrt(4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2)).ravel()
    d=8
    dr=(np.abs(np.exp(-1j*kx*d/2)+np.exp(1j*kx*d/2)-2)**2 if recoil else 2*(1-np.cos(kx*d))).ravel()
    m=om>0; w=dr[m]/om[m]**3; o=om[m]; Dst=w.sum(); v=[]
    for tau in taus:
        fac=2.0 if H is None else np.abs(1-np.exp(1j*o*(tau+H)))**2
        v.append(np.sum(w*absJ[shape](o*tau)**2*fac)/Dst)
    return np.array(v)
def cont_tail(shape,recoil,taus,d=8,a=1.0):
    def f(k):
        sc=lambda y: np.sinc(y/np.pi)
        return 4*(1.5-2*sc(k*d/2)+0.5*sc(k*d)) if recoil else 2*(1-sc(k*d))
    Dst=quad(lambda k: f(k)/k*np.exp(-(k*a)**2),0,20,limit=500)[0]; v=[]
    for tau in taus:
        g=lambda k: f(k)/k*np.exp(-(k*a)**2)*absJ[shape](k*tau)**2*2
        pts=np.pi*np.arange(1,int(20*tau/np.pi))/tau
        v.append(quad(g,0,20,limit=5000,points=pts[:4000] if len(pts) else None)[0]/Dst)
    return np.array(v)
taus=np.array([16,32,64,128,256])
slope=lambda v,t: np.polyfit(np.log(t[-3:]),np.log(v[-3:]),1)[0]
print("(b) tail exponents (fit over last 3 taus of",list(taus),")")
for shape in ('sin2','sin4'):
    for recoil in (False,True):
        lab="%s %-9s"%(shape,'recoil' if recoil else 'dipole')
        out=[]
        for L in (64,128):
            v=lattice_tail(L,shape,recoil,taus); out.append("L=%d: %s slope %.1f"%(L," ".join("%.1e"%x for x in v),slope(v,taus)))
        vc=cont_tail(shape,recoil,taus); out.append("continuum: %s slope %.1f"%(" ".join("%.1e"%x for x in vc),slope(vc,taus)))
        print("  ",lab," | ".join(out),flush=True)
v=lattice_tail(64,'sin2',False,np.array([16,32,64,128]),H=400.0); print("   repro recoil.py dipole L=64 H=400:"," ".join("%.1e"%x for x in v))
