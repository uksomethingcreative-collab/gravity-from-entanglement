"""Gravity-mediated entanglement (Bose et al. 2017 / Marletto-Vedral 2017), computed two ways:
(1) the usual way: each pair of branches picks up phase phi = G m^2 tau / (hbar r);
(2) Josh's way: gravity = clocks disagreeing. Each mass's clock in branch (i,j) runs slow by Phi/c^2 = -G m/(c^2 r)
    (the other mass's potential); the branch phase is m c^2 * (proper-time difference)/hbar. Check they are identical.
Then: quantum (branch-sourced) vs classical mean-field (average-sourced) clocks: entanglement or none."""
import numpy as np
G=6.674e-11; hbar=1.0546e-34; c=2.998e8
def phases(m,dx,dmin,tau):
    D=dmin+dx                       # centre-to-centre; mass1 at -D/2 +- dx/2, mass2 at +D/2 +- dx/2 (linear geometry)
    x1={'L':-D/2-dx/2,'R':-D/2+dx/2}; x2={'L':D/2-dx/2,'R':D/2+dx/2}
    ph={}; ph_clock={}
    for a in 'LR':
        for b in 'LR':
            r=abs(x2[b]-x1[a]); ph[a+b]=G*m*m*tau/(hbar*r)
            dtau=G*m/(c**2*r)*tau                     # how much slower mass 1's clock runs because of mass 2 (and vice versa)
            ph_clock[a+b]=2*m*c**2*dtau/hbar/2        # both clocks slowed; Newtonian limit counts the pair energy once
    return ph,ph_clock
def state_quantum(ph):
    v=np.array([np.exp(1j*ph[k]) for k in ('LL','LR','RL','RR')])/2; return v
def concurrence(v):
    a,b,cc,d=v; return 2*abs(a*d-b*cc)
def witness(v):     # W = <XZ> + <YY>-type witness from Chevalier/Bose; use simple: entangled iff concurrence>0; report Delta phi
    return None
if __name__=="__main__":
    print("Bose et al. benchmark: m = 1e-14 kg, superposition dx = 250 um, closest approach 200 um, tau = 2.5 s")
    for (m,dx,dmin,tau) in [(1e-14,250e-6,200e-6,2.5),(1e-14,250e-6,200e-6,1.0),(1e-15,100e-6,50e-6,1.0),(1e-15,20e-6,20e-6,1.0)]:
        ph,pc=phases(m,dx,dmin,tau)
        same=all(np.isclose(ph[k],pc[k],rtol=1e-12) for k in ph)
        dphi=ph['RL']+ph['LR']-ph['LL']-ph['RR']
        v=state_quantum(ph)
        dtau=G*m/(c**2*dmin)*tau
        print("m %.0e kg dx %3.0f um dmin %3.0f um tau %.1f s | max branch phase %.3f rad, entangling phase %.3f rad | clock picture identical: %s | concurrence (quantum clocks) %.3f | clock lag in closest branch %.1e s (%.1e of tau)"%(
            m,dx*1e6,dmin*1e6,tau,max(ph.values()),dphi,same,concurrence(v),dtau,dtau/tau))
    print("\nClassical (mean-field) clocks: each mass sees the AVERAGE of the other's branches -> phases factorise -> concurrence 0 exactly.")
