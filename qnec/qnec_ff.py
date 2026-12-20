"""Lattice test of the Quantum Null Energy Condition (1+1D form, Wall 1701.03196):
    2 pi <T_kk> >= S'' + (6/c) (S')^2      (weaker original form: 2 pi <T_kk> >= S'')
Free fermions on a ring, N = 802 sites, 401 particles (closed shell), H = -1/2 sum (c^dag_j c_{j+1} + h.c.), v_F = 1, c = 1.
State: vacuum + one right-moving wave packet (carrier k_F + q, width sigma), projected onto empty modes (exact Slater determinant).
Region A = [x_cut, x_cut + N/2). The cut moves along the null direction k = d/dx^-, x^- = t - x: each step t -> t+1, x_cut -> x_cut-1,
so affine lambda advances by 2 per step. Finite differences in lambda: S' = (S+ - S-)/4, S'' = (S+ - 2S + S-)/4.
T_kk = T_{--} = vacuum-subtracted energy density at the cut (bond across the cut), exact for right-movers."""
import numpy as np, sys
N=802; M=401
k=2*np.pi*(np.arange(N)-N//2)/N; j=np.arange(N)
U=np.exp(1j*np.outer(j,k))/np.sqrt(N); eps=-np.cos(k)       # single-particle eigenmodes
occ=np.abs(k)<np.pi/2; assert occ.sum()==M
def corr(t,extra=None):
    ph=np.exp(-1j*eps*t); Uo=U[:,occ]*ph[occ]; C=Uo@Uo.conj().T           # <c_i^dag c_j> stored as C[i,j]^* convention: use C = sum u u^dag
    if extra is not None:
        a=extra*ph; p=U@a; C=C+np.outer(p,p.conj())
    return C
def S_of(C,s):
    z=np.linalg.eigvalsh(C[np.ix_(s,s)]); z=np.clip(z.real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def bond_e(C,x):  # energy of the bond (x-1, x): -1/2 (c^dag_{x-1} c_x + h.c.)
    return -np.real(C[x,x-1])   # = -1/2 * 2 Re <c^dag_{x-1} c_x>
def run(q,sigma,xp=300,steps=140,x0=None):
    # packet amplitudes in the mode basis, restricted to empty modes
    psi=np.exp(-(j-xp)**2/(4*sigma**2))*np.exp(1j*(np.pi/2+q)*(j-xp))
    a=U.conj().T@psi; a[occ]=0; a/=np.linalg.norm(a)
    E=np.sum(np.abs(a)**2*eps)
    x0=x0 if x0 is not None else xp+steps//2
    S=[];Sv=[];T=[]
    for n in range(steps):
        t=float(n); x=(x0-n)%N; s=(x+np.arange(N//2))%N
        C=corr(t,a); Cv=corr(t)
        S.append(S_of(C,s)); Sv.append(S_of(Cv,s)); T.append(bond_e(C,x)-bond_e(Cv,x))
    S=np.array(S); Sv=np.array(Sv); T=np.array(T)
    Sp=(S[2:]-S[:-2])/4; Spp=(S[2:]-2*S[1:-1]+S[:-2])/4; Tm=T[1:-1]
    gap=2*np.pi*Tm-Spp-6*Sp**2; gapw=2*np.pi*Tm-Spp
    vSpp=(Sv[2:]-2*Sv[1:-1]+Sv[:-2])/4
    return dict(E=E,gap=gap,gapw=gapw,T=Tm,Sp=Sp,Spp=Spp,vac_Spp=vSpp,S=S)
if __name__=="__main__":
    print("QNEC on a free-fermion ring (N=%d). gap = 2pi T_kk - S'' - 6 S'^2 must be >= 0"%N)
    for q,sig in ((0.3,8),(0.3,16),(0.15,16),(0.15,32),(0.6,8)):
        r=run(q,sig)
        i=np.argmin(r['gap']); tot=2*np.pi*np.sum(r['T'])
        print(" q=%.2f sigma=%2d E=%.4f | min gap %+.2e (at T=%.2e, S''=%+.2e, 6S'^2=%.2e) | min weak gap %+.2e | vacuum |S''| max %.1e | integrated 2pi T %.3f vs int(S''+6S'^2) %.3f"
              %(q,sig,r['E'],r['gap'][i],r['T'][i],r['Spp'][i],6*r['Sp'][i]**2,r['gapw'].min(),np.abs(r['vac_Spp']).max(),tot,np.sum(r['Spp']+6*r['Sp']**2)),flush=True)
