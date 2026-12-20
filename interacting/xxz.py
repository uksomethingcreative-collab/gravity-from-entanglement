"""Corner 3: does the local balance hold for INTERACTING matter?  XXZ chain (interacting fermions via Jordan-Wigner):
  H = sum_j [ S^x S^x + S^y S^y + Delta S^z S^z ]_{j,j+1},  open chain of N sites, exact diagonalisation.
Critical for -1 < Delta <= 1, Luttinger liquid with sound speed v = pi sqrt(1-Delta^2) / (2 arccos Delta)  (v = 1 at Delta = 0).
Region A = first l sites (touching the open end). Perturbation: a smooth bump in bond strength inside A,  V = sum_j f_j h_{j,j+1}.
Exact first-order change of the region's modular energy:  d<K_A> = Tr(d rho_A K_A),  K_A = -log rho_A,
  d|0> from (H - E0) d|0> = -(V - <V>)|0>  (solved iteratively, exact to solver tolerance).
Local (Bisognano-Wichmann / Cardy-Tonni boundary-interval) prediction:  (2 pi / v) sum_j beta(x_j) d e_j,
  beta(x) = (Leff/pi) (cos(pi x/Leff) - cos(pi lA/Leff)) / sin(pi lA/Leff),  wall at x = 0, site j at x = j + 1, Leff = N + 1,
  entangling point lA = l + 1/2; d e_j = first-order change of the energy density (bond energies split half to each site)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, time
def ops(N):
    sx=sp.csr_matrix([[0,.5],[.5,0]]); sy=sp.csr_matrix([[0,-.5j],[.5j,0]]); sz=sp.csr_matrix([[.5,0],[0,-.5]]); I=sp.identity(2,format='csr')
    def site(o,j): return sp.kron(sp.kron(sp.identity(2**j,format='csr'),o),sp.identity(2**(N-j-1),format='csr'),format='csr')
    return [site(sx,j) for j in range(N)],[site(sy,j) for j in range(N)],[site(sz,j) for j in range(N)]
def bonds(N,Delta,X,Y,Z):
    return [ (X[j]@X[j+1]+Y[j]@Y[j+1]).real+Delta*(Z[j]@Z[j+1]) for j in range(N-1)]
def run(N,Delta,ls,X,Y,Z):
    b=bonds(N,Delta,X,Y,Z); H=sum(b).tocsr()
    E,V0=spl.eigsh(H,k=1,which='SA',tol=1e-13); psi=V0[:,0]; E0=E[0]
    v=np.pi*np.sqrt(1-Delta**2)/(2*np.arccos(Delta)) if Delta<1 else np.pi/2
    out=[]
    for l in ls:
        j=np.arange(N-1); centre=(l-1)/2; f=np.exp(-((j+0.5)-centre)**2/(2*(l/5)**2)); f[j>=l-1]=0   # bump on bonds fully inside A
        Vop=sum(fk*bk for fk,bk in zip(f,b) if fk>1e-12).tocsr()
        rhs=-(Vop@psi-(psi@(Vop@psi))*psi)
        A=(H-E0*sp.identity(2**N,format='csr')).tocsr()
        dpsi,info=spl.minres(A,rhs,rtol=1e-12,maxiter=20000); dpsi-=(psi@dpsi)*psi
        M=psi.reshape(2**l,-1); dM=dpsi.reshape(2**l,-1)
        rho=M@M.T; drho=dM@M.T+M@dM.T
        w,U=np.linalg.eigh(rho); w=np.clip(w,1e-300,None); K=(U*(-np.log(w)))@U.T
        # weight on near-pure modes (precision flag)
        dK=np.trace(drho@K)
        de_b=np.array([psi@(bk@dpsi)*2 for bk in b])     # first-order change of each bond energy (V's own term excluded: state change only)
        de=np.zeros(N); de[:-1]+=de_b/2; de[1:]+=de_b/2
        x=np.arange(N)+1.0; L=N+1.0; lA=l+0.5
        beta=(L/np.pi)*(np.cos(np.pi*x/L)-np.cos(np.pi*lA/L))/np.sin(np.pi*lA/L)
        pred=2*np.pi/v*np.sum(beta[:l]*de[:l])
        out.append((l,dK,pred,info,w.min()))
    return out,v
if __name__=="__main__":
    N=int(sys.argv[1]) if len(sys.argv)>1 else 16
    X,Y,Z=ops(N)
    print("N = %d open XXZ chain; region = first l sites; exact d<K_A> vs local prediction (2pi/v) sum beta de"%N)
    for Delta in (0.0,0.5,-0.5,0.9):
        t=time.time(); res,v=run(N,Delta,(4,6,8),X,Y,Z)
        for l,dK,pred,info,wmin in res:
            print("  Delta=%+.1f (v=%.3f)  l=%2d  exact %+.5f  local %+.5f  ratio %.4f  [solver %d, min eig rho_A %.0e]"%(Delta,v,l,dK,pred,dK/pred,info,wmin),flush=True)
        print("     (%.0f s)"%(time.time()-t),flush=True)
