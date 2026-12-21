"""Exact free fermions with hopping scaled by lam, so that v = lam. No interaction, no truncation.
Uses the T_kk convention of tebd_kick.py (e and j/v, without a further 1/v) to test whether R as coded depends on units of H.
Prints raw R (tebd_kick convention) and v*R (T = e/v). A velocity-independent R must agree with the lam = 1 row when the
state is the same (eps*lam = 1), and must tend to the same limit for eps = 1."""
import numpy as np
def S_of(C,s):
    z=np.clip(np.linalg.eigvalsh(C[np.ix_(s,s)]).real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def run(lam,eps,w,d=2):
    t0=3*w+10; nst=5*w+4; x0=3*w+t0+nst+10; N=int(x0+t0+nst+8*w+10); N+=N%2; xc0=int(x0+t0+5*w)   # t0 is in units of 1/v here
    H=-0.5*lam*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]
    f=np.exp(-((np.arange(N-1)+0.5)-x0)**2/(2*w**2)); g=np.r_[f,0]
    A=H.copy(); i=np.arange(N-1); A[i,i+1]*=f; A[i+1,i]*=f
    ea,Va=np.linalg.eigh(A); P=(Va*np.exp(-1j*eps*ea))@Va.T@P0; Cv=P0@P0.T; dS=[];Te=[];Tj=[]
    for n in range(nst):
        Q=V@(np.exp(-1j*ev*(t0+n)/lam)[:,None]*(V.T@P)); C=Q@Q.conj().T; xc=xc0-n; s=np.arange(xc,N); dS.append(S_of(C,s)-S_of(Cv,s))
        D=C-Cv; eb=lambda b:-lam*np.real(D[b+1,b]); J=lambda b:-0.5*lam**2*np.imag(D[b+2,b])
        Te.append(.25*eb(xc-2)+.5*eb(xc-1)+.25*eb(xc)); Tj.append((.125*J(xc-3)+.375*J(xc-2)+.375*J(xc-1)+.125*J(xc))/lam)
    S=np.array(dS); Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d); Tm=(.5*(np.array(Te)+np.array(Tj)))[d:-d]
    c=Tm>.5*Tm.max(); return np.median((Spp[c]+6*Sp[c]**2)/(2*np.pi*Tm[c])),Tm.max()
if __name__=="__main__":
    for w in (8,16):
        for lam in (1.0,1.2990,0.6495):
            for eps in sorted({1.0,1/lam}):
                r,T=run(lam,eps,w); print("free w=%d v=%.4f eps*v=%.4f diffstep2 raw R(mix) %.5f  v*R %.5f  Tmax %.2e"%(w,lam,eps*lam,r,lam*r,T),flush=True)
