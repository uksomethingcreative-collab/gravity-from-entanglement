"""Exact free-fermion reference on an OPEN chain (same geometry as the TEBD runs), to validate the TeNPy pipeline at Delta = 0.
Vacuum-subtracted entropy dS = S - S_vac (removes the open-chain log-sin profile and the alternating term; the cut stays near the
middle, where S_vac' ~ 0). Kick: U = exp(-i eps sum_b f_b h_b), right-mover swept by a null-moving cut; T_kk = e, j, mix."""
import numpy as np, os
SMOOTH_S=os.environ.get('SMOOTH_S','0')=='1'
def setup(N):
    H=-0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); return H,ev,V,V[:,:N//2]
def S_of(C,s):
    z=np.linalg.eigvalsh(C[np.ix_(s,s)]); z=np.clip(z.real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def run(N,eps,w,x0,t0,xc0,nst,diffstep=1):
    H,ev,V,Phi0=setup(N); b=np.arange(N-1); f=np.exp(-((b+0.5)-x0)**2/(2*w**2))
    A=np.zeros((N,N)); A[b,b+1]=-0.5*f; A[b+1,b]=-0.5*f; ea,Va=np.linalg.eigh(A); u=(Va*np.exp(-1j*eps*ea))@Va.conj().T
    Phi=u@Phi0; Cv=Phi0@Phi0.conj().T
    G=lambda C,a,bb: C[bb,a]
    S=[];Sv=[];T={'e':[],'j':[],'mix':[]}
    for n in range(nst):
        t=t0+n; xc=xc0-n
        Pt=V@(np.exp(-1j*ev*t)[:,None]*(V.conj().T@Phi)); C=Pt@Pt.conj().T
        s=np.arange(xc,N); S.append(S_of(C,s)); Sv.append(S_of(Cv,s))
        eb=lambda CC,bb: -np.real(G(CC,bb,bb+1))
        e=sum(wt*(eb(C,xc-1+o)-eb(Cv,xc-1+o)) for o,wt in ((-1,.25),(0,.5),(1,.25)))   # [1/4,1/2,1/4] filter removes the 2k_F = pi ripple
        Jf=lambda CC,bb: -0.5*np.imag(G(CC,bb,bb+2))
        jv=sum(wt*(Jf(C,xc-2+o)-Jf(Cv,xc-2+o)) for o,wt in ((-1,.125),(0,.375),(1,.375),(2,.125)))   # same filter, centred on the cut
        T['e'].append(e); T['j'].append(jv); T['mix'].append(0.5*(e+jv))
    dS=np.array(S)-np.array(Sv); dS=np.convolve(dS,[.25,.5,.25],mode='same')[1:-1] if SMOOTH_S else dS; d=diffstep
    if SMOOTH_S:
        for key in T: T[key]=T[key][1:-1]
    Sp=(dS[2*d:]-dS[:-2*d])/(4*d); Spp=(dS[2*d:]-2*dS[d:-d]+dS[:-2*d])/(4*d*d)
    out={}
    for key in T:
        Tm=np.array(T[key])[d:-d]; core=Tm>0.5*Tm.max(); out[key]=np.median((Spp[core]+6*Sp[core]**2)/(2*np.pi*Tm[core]))
    return out,dS
if __name__=="__main__":
    N=200; w=8; x0=50; t0=3*w+10; xc0=int(x0+t0+5*w); nst=10*w//2+4
    for d in (1,2):
        o,dS=run(N,1.0,w,x0,t0,xc0,nst,d); print("open N=%d w=%d diffstep %d: R(e) %.4f R(j) %.4f R(mix) %.4f"%(N,w,d,o['e'],o['j'],o['mix']))
