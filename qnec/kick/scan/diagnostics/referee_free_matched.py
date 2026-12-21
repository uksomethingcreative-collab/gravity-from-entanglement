# Referee scratch (2026-12-21), copied from /tmp. Usage: python3 referee_free_matched.py scan 8,12  |  python3 referee_free_matched.py v 0.649519
"""Referee scratch: exact free chain with hopping lam (v=lam) in the EXACT tebd_kick/run_next geometry (t0 in time units,
samples every 1/v, cut one site per sample). Same estimators as free_open (filters, diffstep2, core T>0.5Tmax, median),
plus estimator variants: core threshold 0.3/0.7, mean instead of median."""
import numpy as np, sys
def S_of(C,s):
    z=np.clip(np.linalg.eigvalsh(C[np.ix_(s,s)]).real,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z))
def run(lam,eps,w,d=2):
    v=lam; t0=3*w+10; nst=10*w//2+4; x0=int(3*w+v*(t0+nst)+10); N=int(x0+v*(t0+nst)+8*w+10); N+=N%2; xc0=int(x0+v*t0+5*w)
    H=-0.5*lam*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]; Cv=P0@P0.T
    f=np.exp(-((np.arange(N-1)+0.5)-x0)**2/(2*w**2)); A=H.copy(); i=np.arange(N-1); A[i,i+1]*=f; A[i+1,i]*=f
    ea,Va=np.linalg.eigh(A); P=(Va*np.exp(-1j*eps*ea))@Va.T@P0
    dS=[];Te=[];Tj=[]
    for n in range(nst):
        Q=V@(np.exp(-1j*ev*(t0+n/v))[:,None]*(V.T@P)); C=Q@Q.conj().T; xc=xc0-n; s=np.arange(xc,N)
        dS.append(S_of(C,s)-S_of(Cv,s)); D=C-Cv
        eb=lambda b:-lam*np.real(D[b+1,b]); J=lambda b:-0.5*lam**2*np.imag(D[b+2,b])
        Te.append(.25*eb(xc-2)+.5*eb(xc-1)+.25*eb(xc)); Tj.append((.125*J(xc-3)+.375*J(xc-2)+.375*J(xc-1)+.125*J(xc))/v)
    S=np.array(dS); Sp=(S[2*d:]-S[:-2*d])/(4*d); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d)
    Te=np.array(Te)[d:-d]; Tj=np.array(Tj)[d:-d]; out={}
    for k,T in (('e',Te),('j',Tj),('mix',.5*(Te+Tj))):
        r=v*(Spp+6*Sp**2)/(2*np.pi*T)
        for th in (0.3,0.5,0.7):
            c=T>th*T.max(); out[(k,th,'med')]=np.median(r[c]); out[(k,th,'mean')]=np.mean(r[c])
        out[(k,'ncore')]=int((T>0.5*T.max()).sum())
    return N,out
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=='scan':
        for w in [int(x) for x in sys.argv[2].split(',')]:
            N,o=run(1.0,1.0,w)
            print("w=%2d N=%d ncore %d | R(e/j/mix) %.5f %.5f %.5f | mix th0.3 %.5f th0.7 %.5f mean0.5 %.5f"%(w,N,o[('mix','ncore')],o[('e',.5,'med')],o[('j',.5,'med')],o[('mix',.5,'med')],o[('mix',.3,'med')],o[('mix',.7,'med')],o[('mix',.5,'mean')]),flush=True)
    else:
        lam=float(sys.argv[2])
        for eps in (1.0,1/lam):
            for w in (8,12):
                N,o=run(lam,eps,w); print("v=%.5f eps*v=%.4f w=%d N=%d R(e/j/mix) %.5f %.5f %.5f"%(lam,eps*lam,w,N,o[('e',.5,'med')],o[('j',.5,'med')],o[('mix',.5,'med')]),flush=True)
