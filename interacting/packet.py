"""Corner 3, take 2: add one smooth wave-packet particle (as in chain1d case 1), region = first l sites at the open end.
Exact d<K_A> = Tr((rho'_A - rho_A) K_A), K_A = -log rho_A of the ground state; local prediction (2pi/v) sum beta d<h_j>.
 - free control (large N) via correlation matrices;
 - ED for Delta = 0 (must match control at the same N) and interacting Delta.
Fermion creation via Jordan-Wigner: c_j^dag = prod_{k<j}(-2 S^z_k) S^+_j. XX part (S+S- + h.c.)/2 = hopping +1/2: dispersion cos k,
filled for cos k < 0; packet carrier k = pi/2 - q (empty side); c^dag on filled modes vanishes, so at Delta = 0 O|0> is automatically projected (not exactly for Delta != 0; irrelevant to the test, which is linear in rho_1)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys
def beta_w(N,l):
    x=np.arange(N)+1.0; L=N+1.0; lA=l+0.5
    return (L/np.pi)*(np.cos(np.pi*x/L)-np.cos(np.pi*lA/L))/np.sin(np.pi*lA/L)
def packet_amp(N,l,q,wf):
    j=np.arange(N); c=(l-1)/2; g=np.exp(-(j-c)**2/(4*(l*wf)**2))*np.exp(1j*(np.pi/2-q)*j); g[j>=l]=0; return g
def free(N,l,q=0.4,wf=1/6):
    H=0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); e,u=np.linalg.eigh(H); occ=e<0; C=u[:,occ]@u[:,occ].T
    g=packet_amp(N,l,q,wf); p=u[:,~occ]@(u[:,~occ].T@g); p/=np.linalg.norm(p); dC=np.outer(p.conj(),p)
    s=np.arange(l); z,Z=np.linalg.eigh(C[np.ix_(s,s)]); z=np.clip(z,1e-15,1-1e-15); h=(Z*np.log((1-z)/z))@Z.T
    dK=np.real(np.sum(h*dC[np.ix_(s,s)].T))
    deb=np.real(dC[np.arange(N-1),np.arange(1,N)]+dC[np.arange(1,N),np.arange(N-1)])*0.5; de=np.zeros(N); de[:-1]+=deb/2; de[1:]+=deb/2
    return dK, 2*np.pi*np.sum(beta_w(N,l)[:l]*de[:l]), np.sum(de[:l])/np.sum(de)
def ed(N,Delta,ls,q=0.4,wf=1/6):
    sp_=sp.csr_matrix([[0,1],[0,0]]); sz=sp.csr_matrix([[.5,0],[0,-.5]]); I2=sp.identity(2,format='csr')
    def site(o,j): return sp.kron(sp.kron(sp.identity(2**j,format='csr'),o),sp.identity(2**(N-j-1),format='csr'),format='csr')
    Sp=[site(sp_,j) for j in range(N)]; Sz=[site(sz,j) for j in range(N)]
    b=[0.5*(Sp[j]@Sp[j+1].T+Sp[j].T@Sp[j+1])+Delta*(Sz[j]@Sz[j+1]) for j in range(N-1)]; H=sum(b).tocsr()
    E,V0=spl.eigsh(H,k=1,which='SA',tol=1e-13); psi=V0[:,0]
    v=np.pi*np.sqrt(1-Delta**2)/(2*np.arccos(Delta))
    # JW strings
    diag_str=np.ones(2**N); cd=[]
    for j in range(N):
        cd.append(sp.diags(diag_str)@Sp[j]); diag_str=diag_str*(-2*Sz[j].diagonal())
    out=[]
    for l in ls:
        g=packet_amp(N,l,q,wf); O=sum(gk*cd[k] for k,gk in enumerate(g) if abs(gk)>1e-12)
        phi=O@psi; phi/=np.linalg.norm(phi)
        def rhoA(st):
            M=st.reshape(2**l,-1); return M@M.conj().T
        r0=rhoA(psi); r1=rhoA(phi); w,U=np.linalg.eigh(r0); wc=np.clip(w,1e-300,None); K=(U*(-np.log(wc)))@U.conj().T
        dK=np.real(np.trace((r1-r0)@K))
        de_b=np.array([np.real(phi.conj()@(bk@phi))-np.real(psi@(bk@psi)) for bk in b]); de=np.zeros(N); de[:-1]+=de_b/2; de[1:]+=de_b/2
        pred=2*np.pi/v*np.sum(beta_w(N,l)[:l]*de[:l])
        # weight of the change on tiny-eigenvalue modes (precision flag)
        tiny=w<1e-12; wt=np.real(np.trace(U[:,tiny].conj().T@(r1-r0)@U[:,tiny])) if tiny.any() else 0.0
        out.append((l,dK,pred,np.sum(de[:l])/np.sum(de),wt))
    return out,v
if __name__=="__main__":
    print("free control (correlation matrices): ratio exact/local, energy fraction inside A")
    for N,ls in ((18,(8,10)),(400,(10,20,40,80,160))):
        for l in ls:
            dK,pr,fin=free(N,l); print("   N=%3d l=%3d  exact %.4f  local %.4f  ratio %.4f  inside %.3f"%(N,l,dK,pr,dK/pr,fin),flush=True)
    N=int(sys.argv[1]) if len(sys.argv)>1 else 18
    for Delta in (0.0,0.3,0.6,-0.3,-0.6):
        res,v=ed(N,Delta,(8,10))
        for l,dK,pr,fin,wt in res:
            print("ED N=%d Delta=%+.1f v=%.3f l=%2d  exact %.4f  local %.4f  ratio %.4f  inside %.3f  weight on near-pure modes %.0e"%(N,Delta,v,l,dK,pr,dK/pr,fin,wt),flush=True)
