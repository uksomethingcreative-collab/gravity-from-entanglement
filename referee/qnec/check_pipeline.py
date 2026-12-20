"""Referee check B: independent re-implementation of qnec/qnec_ff.py with variants.
 mode 'two'  : author's construction (region [x, x+N/2) at time t, BOTH endpoints moved along x^-, vacuum-subtracted).
 mode 'one'  : proper single-cut QNEC. Left endpoint moves along x^- (t+1, x-1); right endpoint moves along x^+ (x^- fixed),
               and the left-mover vacuum part S_vac(L)/2 is removed, so S_R depends on the left cut's x^- only.
               T includes the ring Casimir term of the right movers, 2pi T_cas = -(pi/N)^2/6 (vacuum then saturates).
 stride d: finite differences use S(n+-d), dlambda = 2d.
Packet: same as author's (xp, carrier pi/2+q, Gaussian width sigma, projected on empty modes)."""
import numpy as np, sys
def setup(N):
    k=2*np.pi*(np.arange(N)-N//2)/N; j=np.arange(N); occ=np.abs(k)<np.pi/2
    assert occ.sum()==N//2 and (N//2)%2==1, "closed shell needs odd particle number"
    U=np.exp(1j*np.outer(j,k))/np.sqrt(N); eps=-np.cos(k)
    row=np.array([np.sum(np.exp(1j*k[occ]*r)).real/N for r in range(N)])
    return k,j,occ,U,eps,row
def S_of(c):
    z=np.linalg.eigvalsh(c); z=z[(z>1e-16)&(z<1-1e-16)]; return -np.sum(z*np.log(z)+(1-z)*np.log1p(-z))
def run(N,q,sigma,mode='two',steps=200,xp=300,L0=None,stride=1):
    k,j,occ,U,eps,row=setup(N)
    psi=np.exp(-(j-xp)**2/(4*sigma**2))*np.exp(1j*(np.pi/2+q)*(j-xp))
    a=U.conj().T@psi; a[occ]=0; a/=np.linalg.norm(a)
    x0=xp+steps//2; S=[];T=[];SL=[]
    L0=L0 if L0 is not None else (N//2 if mode=='two' else N//2-steps)
    for n in range(steps):
        p=U@(a*np.exp(-1j*eps*n)); x=(x0-n)%N
        L=L0 if mode=='two' else L0+2*n
        s=(x+np.arange(L))%N; idx=np.arange(L)
        Cv=row[np.abs(idx[:,None]-idx[None,:])]
        C=Cv+np.outer(p[s],p[s].conj())
        Sv=S_of(Cv)
        S.append(S_of(C)-(Sv if mode=='two' else Sv/2)); T.append(-np.real(p[x]*np.conj(p[(x-1)%N])))
    S=np.array(S); T=np.array(T); d=stride; dl=2.0*d
    Sp=(S[2*d:]-S[:-2*d])/(2*dl); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/dl**2; Tm=T[d:-d]
    if mode=='one': Tm=Tm-(np.pi/N)**2/6/(2*np.pi)
    return Tm,Sp,Spp
def stats(Tm,Sp,Spp,N,mode):
    Tc=Tm+((np.pi/N)**2/6/(2*np.pi) if mode=='one' else 0)  # excitation part, for binning
    M=Tc.max(); R=(Spp+6*Sp**2-2*np.pi*(Tm-Tc))/(2*np.pi*Tc)  # excess over the (saturating) vacuum, per unit excitation energy
    ok=Tc>1e-7*M; core=np.median(R[Tc>0.1*M])
    def band(lo,hi):
        m=(Tc>lo*M)&(Tc<=hi*M); return R[m].max() if m.any() else np.nan
    gap=2*np.pi*Tm-Spp-6*Sp**2
    return core,band(1e-4,1e-2),band(1e-6,1e-4),R[ok].max(),gap.min()
if __name__=="__main__":
    q=0.3
    print("mode N stride sigma | core median R | maxR [1e-4,1e-2] | maxR [1e-6,1e-4] | max R (T>1e-7Tmax) | min gap")
    cfgs=[a.split(',') for a in sys.argv[1:]] or [('two','802','1')]
    for mode,N,st in cfgs:
        N=int(N); st=int(st)
        for sig in (6,8,12,16,24):
            r=run(N,q,sig,mode=mode,stride=st)
            print("%s %5d %d %3d | %.3f | %.3f | %.3f | %.3f | %+.2e"%((mode,N,st,sig)+stats(*r,N,mode)),flush=True)
