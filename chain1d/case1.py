"""Case 1: same energy, different entanglement. Fermion chain (fermions.py). 
 (P) one particle in a wave packet: the entanglement of region A changes; at first order (mixing in the particle with weight e)
     delta S_A = delta<K_A> (first law).
 (W) a classical-style density wave: the vacuum acted on by a local phase twist D = exp(i sum_j alpha_j n_j). D is a product of
     one-site unitaries, so the entanglement of EVERY region is exactly unchanged (delta S = 0), but energy is added.
     delta<K_A> = Tr(h_A delta C_A) is then the relative entropy (>= 0). Amplitude chosen so that the energy matches (P).
Gravity sourced by energy (Jacobson/Einstein) responds to delta<K>, identical in form for both; gravity sourced by entanglement
responds to delta S, which is zero for (W)."""
import numpy as np
from fermions import N,H,C,u,occ,x0,vF,packet
from scipy.optimize import brentq
def hA_of(s,clip=1e-14):
    z,Z=np.linalg.eigh(C[np.ix_(s,s)]); z=np.clip(z,clip,1-clip); return (Z*np.log((1-z)/z))@Z.T
def local(dC,s,R):
    bond=-2*np.real(dC[np.arange(N-1),np.arange(1,N)]); de=np.zeros(N); de[:-1]+=bond/2; de[1:]+=bond/2
    Re=R+0.5; beta=(Re**2-(s-x0)**2)/(2*Re); return 2*np.pi/vF*np.sum(beta*de[s]), de
print(" R | state | energy | delta S_A | delta<K_A> exact | local (2pi/vF) sum beta deps | ratio")
for R in (20,40):
    s=np.arange(x0-R,x0+R+1); h=hA_of(s); sig=R/3
    psi=packet(sig,0.1); dCp=np.outer(psi.conj(),psi); Ep=np.real(psi.conj()@H@psi)
    dKp=np.real(np.trace(h@dCp[np.ix_(s,s)])); predp,_=local(dCp,s,R)
    def twist(a):
        al=a*np.exp(-(np.arange(N)-x0)**2/(2*sig**2)); D=np.exp(1j*al)
        Cn=np.conj(D)[:,None]*C*D[None,:]; return Cn-C
    def Ew(a): return np.real(np.trace(H@twist(a).T))
    a=brentq(lambda a: Ew(a)-Ep,1e-4,50.0)
    dCw=twist(a); dKw=np.real(np.trace(h@dCw[np.ix_(s,s)].T)); predw,_=local(dCw.T,s,R)
    print("%3d | particle      | %.4f | = d<K> (first law) | %.4f | %.4f | %.4f"%(R,Ep,dKp,predp,dKp/predp))
    print("%3d | density wave  | %.4f | 0 (exact)          | %.4f | %.4f | %.4f   (twist amplitude %.3f)"%(R,Ew(a),dKw,predw,dKw/predw,a),flush=True)
