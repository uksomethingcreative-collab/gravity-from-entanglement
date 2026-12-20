"""Branch-by-branch balance vs balance on averages, for the BMV set-up.
Gravity from the local balance = Poisson for the conformal factor (sections 3-4 of NOTE.md), with the clock part Phi = Psi (gamma = 1).
Two masses (energy E each) on a 3D lattice; mass 1 at -D/2 +- dx/2, mass 2 at +D/2 +- dx/2 along x, far from the walls.
 - branch-wise: each of the four branches (LL, LR, RL, RR) has its own geometry psi_ij from its own source; each mass's clock runs at
   the rate set by the OTHER mass's field in that branch; branch phase phi_ij = E1*psi_2(x1) + E2*psi_1(x2) (units hbar = 1, per unit time)
 - on averages: one geometry sourced by the average over branches (what a balance of expectation values gives); each mass feels the
   average field, so the phase splits into (mass-1 term)+(mass-2 term) and the entangling combination vanishes.
Entangling phase dphi = phi_LR + phi_RL - phi_LL - phi_RR; analytic Newton: G E^2 (1/r_LR + 1/r_RL - 1/r_LL - 1/r_RR)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
L=97; c=L//2; n=L**3; G=1.0; E=1.0
idx=np.arange(n).reshape(L,L,L)
A=sp.diags(np.full(n,6.0))
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel()
    A=A-sp.coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n))-sp.coo_matrix((np.ones(len(a)),(b,a)),shape=(n,n))
A=A.tocsr()
def field(points,weights):
    s=np.zeros(n)
    for p,wt in zip(points,weights): s[idx[p]]+=4*np.pi*G*E*wt
    return spl.cg(A,s,rtol=1e-12,maxiter=50000)[0]
for D,dx in ((12,6),(16,8),(20,4)):
    x1={'L':c-D//2-dx//2,'R':c-D//2+dx//2}; x2={'L':c+D//2-dx//2,'R':c+D//2+dx//2}
    P1={k:(v,c,c) for k,v in x1.items()}; P2={k:(v,c,c) for k,v in x2.items()}
    f1={k:field([P1[k]],[1.0]) for k in 'LR'}; f2={k:field([P2[k]],[1.0]) for k in 'LR'}
    ph={a+b: E*f2[b][idx[P1[a]]]+E*f1[a][idx[P2[b]]] for a in 'LR' for b in 'LR'}
    d_branch=ph['LR']+ph['RL']-ph['LL']-ph['RR']
    r=lambda a,b: abs(x2[b]-x1[a]); d_newton=2*G*E*E*(1/r('L','R')+1/r('R','L')-1/r('L','L')-1/r('R','R'))
    f1avg=0.5*(f1['L']+f1['R']); f2avg=0.5*(f2['L']+f2['R'])
    pa={a+b: E*f2avg[idx[P1[a]]]+E*f1avg[idx[P2[b]]] for a in 'LR' for b in 'LR'}
    d_avg=pa['LR']+pa['RL']-pa['LL']-pa['RR']
    print("D=%d dx=%d: entangling phase per unit time  branch-wise %.5f | Newton (continuum) %.5f | ratio %.3f | on averages %.1e"%(D,dx,d_branch,d_newton,d_branch/d_newton,d_avg),flush=True)
