# Apply the step2 R_est finite-difference/window machinery to EXACT CFT S,T (saturating, R=1 pointwise): pure estimator error.
import numpy as np
from scipy.integrate import solve_ivp
def series(w,eps,du=2.0,off=0.0):
    u=np.arange(-8*w,8*w,du)+off
    # flow map of eps f d/du, f=exp(-u^2/2w^2): integrate F and derivatives via dense numeric (high-res grid then spline-free: compute analytically with ODE on each point)
    def rhs(s,y):
        X,D1,D2,D3=y.reshape(4,-1); g=np.exp(-X**2/(2*w**2)); f1=-X/w**2*g; f2=(X**2/w**4-1/w**2)*g; f3=(-X**3/w**6+3*X/w**4)*g
        return np.concatenate([eps*g, eps*f1*D1, eps*(f2*D1**2+f1*D2), eps*(f3*D1**3+3*f2*D1*D2+f1*D3)])
    y0=np.concatenate([u,np.ones_like(u),np.zeros_like(u),np.zeros_like(u)])
    X,D1,D2,D3=solve_ivp(rhs,(0,1),y0,rtol=1e-12,atol=1e-15).y[:,-1].reshape(4,-1)
    S=-np.log(D1)/12; sch=D3/D1-1.5*(D2/D1)**2; T=-sch/(24*np.pi)
    return S,T
def R_est(S,T,th):
    def one(S,T):
        d=2; Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d); L=Spp+6*Sp**2
        T=T[d:-d]; a=T>th*T.max(); return L[a].sum()/(2*np.pi*T[a].sum())
    pa=lambda x:0.5*(x[1:]+x[:-1]); return 0.5*(one(S,T)+one(pa(S),pa(T)))
if __name__=='__main__':
 # n-step: u step is 2 per sample (cut moves 1 site left while packet moves right 1)
 for th in (0.3,0.5):
   for eps in (1.0,-1.0):
     out=[]
     for w in (8,12,16,24,32,48,64,96):
         r=np.mean([R_est(*series(w,eps,2.0,o),th) for o in (0,0.5,1.0,1.5)])
         out.append((w,r-1,(r-1)*w*w))
     print('th',th,'eps',eps,' '.join(f'w{w}:{a:+.4f}({b:+.2f})' for w,a,b in out))
