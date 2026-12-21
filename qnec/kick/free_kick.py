"""Pre-registered plan (referee/plan_interacting_qnec/REPORT.md), step 1: exact free control.
State: vacuum kicked by U = exp(-i eps sum_b f_b h_b), f_b = exp(-(b - x0)^2/(2 w^2)), h_b = bond energy -1/2(c_b^dag c_{b+1} + h.c.).
In the continuum CFT this is a conformal-type state that saturates the 1+1D QNEC (R = 1). It splits into left and right movers;
after they separate, a cut moving along the null direction sweeps the right-mover. R = (S'' + 6 S'^2)/(2 pi T_kk) at the core.
T_kk = T_-- with three lattice definitions (claim only trends that survive across all three):
   'e'   : vacuum-subtracted bond energy at the cut
   'j'   : energy current J/v, J_b = i[h_b, h_{b+1}] = (i/4)(c_b^dag c_{b+2} - h.c.), averaged to the cut
   'mix' : (e + j/v)/2   (main definition)
Ring N = 802 (closed shell, 401 particles), v = 1. Steps: t -> t+1, cut -> cut-1 (lambda += 2); single-site differences, plus even-only check."""
import numpy as np, sys, os
N=int(os.environ.get('NRING','802')); M=None
k=2*np.pi*(np.arange(N)-N//2)/N; jj=np.arange(N)
U=np.exp(1j*np.outer(jj,k))/np.sqrt(N); epsk=-np.cos(k); occ=np.abs(k)<np.pi/2
assert N%4==2, 'use N = 4m+2 for a closed shell'
Phi0=U[:,occ]                                   # occupied orbitals (columns), C = Phi Phi^dag, C[i,j] = <c_j^dag c_i>
def kick(eps,w,x0):
    f=np.exp(-((jj+0.5)-x0)**2/(2*w**2))          # bond b between sites b and b+1 (ring)
    A=np.zeros((N,N));
    for b in range(N): A[b,(b+1)%N]+=-0.5*f[b]; A[(b+1)%N,b]+=-0.5*f[b]
    ev,V=np.linalg.eigh(A); u=(V*np.exp(-1j*eps*ev))@V.conj().T
    return u@Phi0
def evolve(Phi,t): return U@(np.exp(-1j*epsk*t)[:,None]*(U.conj().T@Phi))
def S_of(C,s):
    z=np.linalg.eigvalsh(C[np.ix_(s,s)]); z=np.clip(z.real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def G(C,a,b): return C[b%N,a%N]                  # <c_a^dag c_b>
def e_bond(C,b): return -np.real(G(C,b,b+1))     # -1/2 (<c_b^dag c_{b+1}> + c.c.)
def J(C,b): return -0.5*np.imag(G(C,b,b+2))   # energy current; sign checked: j = +e for the right-mover
def run(eps,w,steps_pad=6,diffstep=1):
    x0=N//4;  # far endpoint of A (at cut + N/2) stays >= ~N/2 - 2 t0 - 6w sites from the left-mover
    Phi=kick(eps,w,x0); Cv=Phi0@Phi0.conj().T
    t0=3*w+10                                     # halves separated by 2 t0
    xr=x0+t0                                      # right-mover centre at t0
    xc0=int(round(xr+steps_pad*w)); nst=int(2*steps_pad*w/2)+4   # cut sweeps from ahead of the packet through its centre region
    S=[];T={'e':[],'j':[],'mix':[]}
    for n in range(nst):
        t=t0+n; xc=xc0-n
        Pt=evolve(Phi,t); C=Pt@Pt.conj().T
        s=(xc+np.arange(N//2))%N; S.append(S_of(C,s))
        e=e_bond(C,xc-1)-e_bond(Cv,xc-1)
        jv=0.5*((J(C,xc-2)-J(Cv,xc-2))+(J(C,xc-1)-J(Cv,xc-1)))
        T['e'].append(e); T['j'].append(jv); T['mix'].append(0.5*(e+jv))
    S=np.array(S); d=diffstep
    Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d)
    out={}
    for key in T:
        Tm=np.array(T[key])[d:-d]; i=np.argmax(Tm)
        core=Tm>0.5*Tm.max()
        out[key]=(np.median((Spp[core]+6*Sp[core]**2)/(2*np.pi*Tm[core])),)
    return out,np.array(T['e']),np.array(T['j'])
if __name__=="__main__":
    # sign check of the current: for a right-mover, j should ~ +e
    o,e,jv=run(1.0,8); print("sign check (w=8): sum e = %.4f, sum j = %.4f (should be ~equal and positive for a right-mover)"%(e.sum(),jv.sum()))
