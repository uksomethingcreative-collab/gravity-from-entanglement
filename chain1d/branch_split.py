"""Which side of the balance splits across branches?  Region A around xA.
States: 'particle in A' (branch 1), 'particle in B' (branch 2, leaves A in its vacuum), and the superposition (1+2)/sqrt2.
Modular energy K_A is an operator, so <K_A> must split linearly: d<K>(sup) = 1/2 d<K>(branch 1) + 1/2 d<K>(branch 2) = 1/2 d<K>(1).
Entropy S_A is not linear in the state, so dS(sup) need not split; the excess is the 'which branch' entanglement with B."""
import numpy as np
from fermions import N,H,C,u,occ
from case2 import pk,S
xA,xB,R=300,900,30
A=np.arange(xA-R,xA+R+1); z,Z=np.linalg.eigh(C[np.ix_(A,A)]); z=np.clip(z,1e-14,1-1e-14); hA=(Z*np.log((1-z)/z))@Z.T
pA=pk(xA); pB=pk(xB); pB=pB-pA*np.vdot(pA,pB); pB/=np.linalg.norm(pB)
def dK(p): return np.real(p[A].conj()@hA@p[A])
def dS(p): return S(C+np.outer(p.conj(),p).T,A)-S(C,A)
sup=(pA+pB)/np.sqrt(2)
print("                       d<K_A>     dS_A")
print("branch 1 (in A)      %8.4f  %8.4f"%(dK(pA),dS(pA)))
print("branch 2 (in B)      %8.4f  %8.4f"%(dK(pB),dS(pB)))
print("superposition        %8.4f  %8.4f"%(dK(sup),dS(sup)))
print("average of branches  %8.4f  %8.4f"%(0.5*(dK(pA)+dK(pB)),0.5*(dS(pA)+dS(pB))))
print("excess in sup over branch average: d<K> %.1e,  dS %.4f  (ln 2 = %.4f)"%(dK(sup)-0.5*(dK(pA)+dK(pB)),dS(sup)-0.5*(dS(pA)+dS(pB)),np.log(2)))
