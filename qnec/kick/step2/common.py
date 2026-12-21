"""Step 2 (pre-registered, referee/plan_step2/REPORT.md): dR(w) = R_TEBD(Delta,w) - R_free(v(Delta),w), identical geometry,
same kick (eps = 1 in both), same estimator. Estimator (ported from estimator/final_estimator.py, with the v factor and Tj/v fixed):
  R_k = v * sum_window(S''+6S'^2) / sum_window(2 pi T_k),  T_k in {e, j (=j/v), mix=(e+j/v)/2}, two-site differences,
  averaged over plain and pair-averaged samples; window = sample indices fixed from the FREE series (T_free > th * max), th = 0.05
  (0.02 and 0.1 as systematics)."""
import numpy as np, sys, os
sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def vel(D): return np.pi*np.sqrt(1-D**2)/(2*np.arccos(D))
def geometry(v,w):
    t0=3*w+10; nst=10*w//2+4; x0=int(3*w+v*(t0+nst)+10); N=int(x0+v*(t0+nst)+8*w+10); N+=N%2; return t0,nst,x0,N
def S_of(C,s):
    z=np.clip(np.linalg.eigvalsh(C[np.ix_(s,s)]).real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def free_series(v,w,eps=1.0,offset=0.0):
    t0,nst,x0,N=geometry(v,w); xc0=int(x0+v*t0+5*w); lam=v
    H=-0.5*lam*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]; Cv=P0@P0.T
    f=np.exp(-((np.arange(N-1)+0.5)-(x0+offset))**2/(2*w**2)); A=H.copy(); i=np.arange(N-1); A[i,i+1]*=f/lam; A[i+1,i]*=f/lam
    # kick generator = sum f_b h_b with h_b the UNSCALED bond (-1/2 hopping), as in TEBD (Jxx=f): eps = 1 in both chains
    ea,Va=np.linalg.eigh(A); P=(Va*np.exp(-1j*eps*ea))@Va.T@P0
    dS=[];Te=[];Tj=[]
    for n in range(nst):
        Q=V@(np.exp(-1j*ev*(t0+n/v))[:,None]*(V.T@P)); C=Q@Q.conj().T; xc=xc0-n; s=np.arange(xc,N)
        dS.append(S_of(C,s)-S_of(Cv,s)); Dm=C-Cv
        eb=lambda b:-lam*np.real(Dm[b+1,b]); J=lambda b:-0.5*lam**2*np.imag(Dm[b+2,b])
        Te.append(.25*eb(xc-2)+.5*eb(xc-1)+.25*eb(xc)); Tj.append((.125*J(xc-3)+.375*J(xc-2)+.375*J(xc-1)+.125*J(xc))/v)
    return np.array(dS),np.array(Te),np.array(Tj)
def R_est(dS,Te,Tj,v,win_T,th=0.05):
    """win_T: the FREE mix series used to fix the window (same length as dS)."""
    def one(S,E,J,W):
        d=2; Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d); L=Spp+6*Sp**2
        E=E[d:-d]; J=J[d:-d]; W=W[d:-d]; a=W>th*W.max(); out={}
        for k,T in (('e',E),('j',J),('mix',.5*(E+J))): out[k]=v*L[a].sum()/(2*np.pi*T[a].sum())
        return out
    pa=lambda x:0.5*(x[1:]+x[:-1])
    o1=one(dS,Te,Tj,win_T); o2=one(pa(dS),pa(Te),pa(Tj),pa(win_T))
    return {k:0.5*(o1[k]+o2[k]) for k in o1}
