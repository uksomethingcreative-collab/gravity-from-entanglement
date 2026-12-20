"""How much of d<K_A> comes from modes too close to pure for double precision? Recompute with K_A's eigenvalues capped:
modes with rho_A eigenvalue w < floor get -log(floor). Stable ratios across floors = trustworthy; drifting = precision-limited."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from packet import beta_w, packet_amp
N=16
def build(Delta):
    sp_=sp.csr_matrix([[0,1],[0,0]]); sz=sp.csr_matrix([[.5,0],[0,-.5]])
    def site(o,j): return sp.kron(sp.kron(sp.identity(2**j,format='csr'),o),sp.identity(2**(N-j-1),format='csr'),format='csr')
    Sp=[site(sp_,j) for j in range(N)]; Sz=[site(sz,j) for j in range(N)]
    b=[0.5*(Sp[j]@Sp[j+1].T+Sp[j].T@Sp[j+1])+Delta*(Sz[j]@Sz[j+1]) for j in range(N-1)]; H=sum(b).tocsr()
    E,V0=spl.eigsh(H,k=1,which='SA',tol=1e-14); psi=V0[:,0]
    ds=np.ones(2**N); cd=[]
    for j in range(N): cd.append(sp.diags(ds)@Sp[j]); ds=ds*(-2*Sz[j].diagonal())
    return b,psi,cd
print("N = %d; ratio exact/local for K_A with eigenvalue floor 1e-8 / 1e-10 / 1e-12 / 1e-14 / none"%N)
for Delta in (0.0,0.3,0.6,-0.3,-0.6):
    b,psi,cd=build(Delta); v=np.pi*np.sqrt(1-Delta**2)/(2*np.arccos(Delta))
    for l in (5,6,7,8):
        g=packet_amp(N,l,0.4,1/6); O=sum(gk*cd[k] for k,gk in enumerate(g) if abs(gk)>1e-12); phi=O@psi; phi/=np.linalg.norm(phi)
        r0=(lambda M:M@M.conj().T)(psi.reshape(2**l,-1)); r1=(lambda M:M@M.conj().T)(phi.reshape(2**l,-1))
        w,U=np.linalg.eigh(r0); d=np.real(np.diag(U.conj().T@(r1-r0)@U))
        de_b=np.array([np.real(phi.conj()@(bk@phi))-np.real(psi@(bk@psi)) for bk in b]); de=np.zeros(N); de[:-1]+=de_b/2; de[1:]+=de_b/2
        pred=2*np.pi/v*np.sum(beta_w(N,l)[:l]*de[:l]); rs=[]
        for fl in (1e-8,1e-10,1e-12,1e-14,1e-300): rs.append(np.sum(d*(-np.log(np.maximum(w,fl))))/pred)
        print("  Delta=%+.1f l=%d  "%(Delta,l)+"  ".join("%.4f"%r for r in rs),flush=True)
