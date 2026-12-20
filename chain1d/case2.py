"""Case 2: one particle in a superposition of two distant places A and B, vs a 50/50 mixture.
Local balances: for any region containing only A, delta C_A is identical (the A-B cross term lives off the A block), so delta<K_A>
and every local balance agree exactly. Entanglement between A and B: the superposition is a Slater determinant (Gaussian), so
S_A, S_B, S_AB follow from C' = C + psi psi^dag; the mixture is classical about 'which side', which adds at most ln 2 of correlation."""
import numpy as np
from fermions import N,H,C,u,occ
def pk(xc,sig=10.0,q=0.1):
    j=np.arange(N); p=np.exp(-(j-xc)**2/(4*sig**2))*np.exp(1j*(np.pi/2+q)*(j-xc)); p=u[:,~occ]@(u[:,~occ].T@p); return p/np.linalg.norm(p)
def S(Cm,s):
    z=np.linalg.eigvalsh(Cm[np.ix_(s,s)]); z=np.clip(z.real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
xA,xB,R=300,900,30
if __name__=="__main__":
    pA=pk(xA); pB=pk(xB); pB=pB-pA*np.vdot(pA,pB); pB/=np.linalg.norm(pB)
    sup=(pA+pB)/np.sqrt(2)
    dC_sup=np.outer(sup.conj(),sup); dC_mix=0.5*(np.outer(pA.conj(),pA)+np.outer(pB.conj(),pB))
    A=np.arange(xA-R,xA+R+1); B=np.arange(xB-R,xB+R+1); AB=np.concatenate([A,B])
    print("max |delta C_A(superposition) - delta C_A(mixture)| = %.1e  -> every local balance in A (and in B) is identical"%np.max(np.abs(dC_sup[np.ix_(A,A)]-dC_mix[np.ix_(A,A)])))
    Cs=C+dC_sup.T
    I_vac=S(C,A)+S(C,B)-S(C,AB); I_sup=S(Cs,A)+S(Cs,B)-S(Cs,AB)
    print("mutual information between A and B: vacuum %.4f, superposition %.4f -> extra %.4f (2 ln 2 = %.4f)"%(I_vac,I_sup,I_sup-I_vac,2*np.log(2)))
    print("mixture: only classical 'which side' correlation, extra at most ln 2 = %.4f"%np.log(2))
