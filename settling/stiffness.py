"""Settling model, step 1: is flat space a stable minimum of the field's own zero-point energy (induced gravity, Sakharov)?
Scalar field on a periodic 3D lattice in a static conformally flat metric e^{2 psi} (lapse 1):
  L = sum_i [ 1/2 e^{3 psi_i} phidot_i^2 ] - 1/2 sum_<ij> e^{(psi_i+psi_j)/2} (phi_i - phi_j)^2 - 1/2 m0^2 sum_i e^{3 psi_i} phi_i^2
Zero-point energy E0[psi] = 1/2 sum omega, omega^2 = eig(M^-1/2 K M^-1/2). Ripple psi = eps cos(k x) + c, c fixing the volume sum e^{3 psi}.
Second variation d2E0/eps^2 vs k: positive and growing like k^2 -> stable stiffness (gravity-like); negative -> runaway (no settling)."""
import numpy as np, sys
L=int(sys.argv[1]) if len(sys.argv)>1 else 10; m0=0.2; n=L**3
idx=np.arange(n).reshape(L,L,L); xs=np.unravel_index(np.arange(n),(L,L,L))[0]
bonds=[]
for ax in range(3):
    nb=np.roll(idx,-1,axis=ax).ravel(); bonds.append((idx.ravel(),nb))
def E0(psi):
    Kmat=np.zeros((n,n))
    for a,b in bonds:
        k=np.exp((psi[a]+psi[b])/2); Kmat[a,a]+=k; Kmat[b,b]+=k; Kmat[a,b]-=k; Kmat[b,a]-=k
    mu=np.exp(3*psi); Kmat[np.arange(n),np.arange(n)]+=m0**2*mu
    s=1/np.sqrt(mu); w2=np.linalg.eigvalsh(s[:,None]*Kmat*s[None,:]); return 0.5*np.sum(np.sqrt(w2))
def ripple(eps,j):
    base=eps*np.cos(2*np.pi*j*xs/L)
    c=np.log(n/np.sum(np.exp(3*base)))/3; return base+c
e0=E0(np.zeros(n)); eps=0.02
print("L=%d periodic, m0=%.1f: E0(flat) = %.4f"%(L,m0,e0))
for j in range(1,L//2+1):
    k=2*np.pi*j/L
    d2=(E0(ripple(eps,j))+E0(ripple(-eps,j))-2*e0)/eps**2/n
    print("k=%.3f: second variation per site %+.5f  (/k^2 = %+.4f)"%(k,d2,d2/k**2),flush=True)
