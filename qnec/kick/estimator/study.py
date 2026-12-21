"""Referee step 1 (scan/SUMMARY.md): fix the estimator on the exact free chain before any more TEBD.
Free fermions, open chain, scan geometry (v = 1). Kick centre x0 + delta (delta = sub-site offset). Estimators of R:
  'median' : median over the core (T > 0.5 Tmax) of (S''+6S'^2)/(2 pi T)  [the scan's estimator]
  'int'    : sum_core (S''+6S'^2) / sum_core 2 pi T   (integrated over the core)
  'intall' : same, summed over the whole sweep window (T > 0.05 Tmax)
Each also averaged over delta in {0, 1/4, 1/2, 3/4}. Goal: |R-1| smooth and monotone on a unit-step w grid."""
import numpy as np, sys, os
sys.path.insert(0,'..')
def S_of(C,s):
    z=np.clip(np.linalg.eigvalsh(C[np.ix_(s,s)]).real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def series(w,delta,eps=1.0,k=0,m=0,raw=False):
    t0=3*w+10; nst=10*w//2+4; x0=int(3*w+(t0+nst)+10); N=int(x0+(t0+nst)+8*w+10); N+=N%2; xc0=int(x0+t0+5*w)
    t0+=m; xc0+=m; N+=2*m
    x0+=k; xc0+=k; N+=2   # k shifts packet and cut together by k sites (absolute lattice parity)
    H=-0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]
    b=np.arange(N-1); f=np.exp(-((b+0.5)-(x0+delta))**2/(2*w**2))
    A=np.zeros((N,N)); A[b,b+1]=-0.5*f; A[b+1,b]=-0.5*f; ea,Va=np.linalg.eigh(A); P=(Va*np.exp(-1j*eps*ea))@Va.conj().T@P0; Cv=P0@P0.T
    G=lambda C,a,bb: C[bb,a]; S=[];Sv=[];Te=[];Tj=[]
    for n in range(nst):
        Q=V@(np.exp(-1j*ev*(t0+n))[:,None]*(V.T@P)); C=Q@Q.conj().T; xc=xc0-n; s=np.arange(xc,N)
        S.append(S_of(C,s)); Sv.append(S_of(Cv,s))
        eb=lambda CC,bb: -np.real(G(CC,bb,bb+1)); Jf=lambda CC,bb: -0.5*np.imag(G(CC,bb,bb+2))
        Te.append(sum(wt*(eb(C,xc-1+o)-eb(Cv,xc-1+o)) for o,wt in ((-1,.25),(0,.5),(1,.25))))
        Tj.append(sum(wt*(Jf(C,xc-2+o)-Jf(Cv,xc-2+o)) for o,wt in ((-1,.125),(0,.375),(1,.375),(2,.125))))
    dS=np.array(S)-np.array(Sv); d=2
    if raw: return dS,np.array(Te),np.array(Tj)
    if os.environ.get('PAIR','0')=='1':
        dS=0.5*(dS[1:]+dS[:-1]); Te=0.5*(np.array(Te)[1:]+np.array(Te)[:-1]); Tj=0.5*(np.array(Tj)[1:]+np.array(Tj)[:-1])
    Sp=(dS[2*d:]-dS[:-2*d])/(4*d); Spp=(dS[2*d:]-2*dS[d:-d]+dS[:-2*d])/(4*d*d)
    T=0.5*(np.array(Te)+np.array(Tj))[d:-d]
    return Spp+6*Sp**2, T
def estimators(w,delta):
    L,T=series(w,delta); c=T>0.5*T.max(); a=T>0.05*T.max()
    return np.median(L[c]/(2*np.pi*T[c])), L[c].sum()/(2*np.pi*T[c].sum()), L[a].sum()/(2*np.pi*T[a].sum())
if __name__=="__main__":
    print(" w | |R-1| median(d=0) median(avg) | int(d=0) int(avg) | intall(d=0) intall(avg)")
    for w in range(8,21):
        rs=np.array([estimators(w,dl) for dl in (0,.25,.5,.75)])
        g0=np.abs(1-rs[0]); ga=np.abs(1-rs.mean(axis=0))
        print("%2d | %.4f %.4f | %.4f %.4f | %.4f %.4f"%(w,g0[0],ga[0],g0[1],ga[1],g0[2],ga[2]),flush=True)
