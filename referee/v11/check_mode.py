"""Referee check: single field mode, H = (p^2 + w^2 q^2)/2 + F s(t) q, F = g*drho_k. Integrate classical (coherent-state) equations
through split-hold-recombine; compare final excitation |beta|^2 with |alpha_static|^2 |I|^2, alpha_static = F/sqrt(2 w^3),
I = int s'(t) e^{iwt} dt. Overlap with the undisturbed vacuum is exp(-|beta|^2/2): so D_dyn = (1/2)|beta|^2 = (g^2/4)|drho|^2/w^3 |I|^2."""
import numpy as np
from scipy.integrate import solve_ivp
for w,tau,H in ((1.0,0.3,7.0),(0.7,4.0,20.0),(2.0,10.0,3.0)):
    F=0.37
    def s(t):
        if t<0: return 0
        if t<tau: return np.sin(np.pi*t/(2*tau))**2
        if t<tau+H: return 1
        if t<2*tau+H: return np.cos(np.pi*(t-tau-H)/(2*tau))**2
        return 0
    T=2*tau+H
    sol=solve_ivp(lambda t,y:[y[1],-w**2*y[0]-F*s(t)],(0,T),[0,0],rtol=1e-11,atol=1e-13,max_step=0.01)
    q,p=sol.y[:,-1]; beta2=(w*q**2+p**2/w)/2
    t=np.linspace(0,tau,20001); sp=(np.pi/(2*tau))*np.sin(np.pi*t/tau); J=np.trapezoid(sp*np.exp(1j*w*t),t)
    I=J*(1-np.exp(1j*w*(tau+H)))
    print("w=%.1f tau=%.1f H=%.1f: |beta|^2 = %.6f, |alpha_st|^2|I|^2 = %.6f"%(w,tau,H,beta2,F**2/(2*w**3)*abs(I)**2))
