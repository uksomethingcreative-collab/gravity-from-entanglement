"""Referee check 4b: like check_stencils.py (b) but with the k=0 mode dropped (massless, no IR zero-mode constant in X),
M = 96 / 160 / 224 to check box-size convergence; balls R=3..10 for three 3D stencils; then local area-law fits."""
import numpy as np, sys
sys.path.insert(0,'/home/claude/gravity-from-entanglement/referee/jitter')
from check_stencils import offs3, SC_region
def XP_inf(o,M):
    k=2*np.pi*np.fft.fftfreq(M); KK=np.meshgrid(k,k,k,indexing='ij',sparse=True); w2=np.zeros((M,M,M))
    for d,w in o.items(): w2=w2+w*np.cos(KK[0]*d[0]+KK[1]*d[1]+KK[2]*d[2])
    w2[0,0,0]=1.0; w=np.sqrt(w2); ix=1/(2*w); ix[0,0,0]=0; ip=w/2; ip[0,0,0]=0
    return np.fft.ifftn(ix).real, np.fft.ifftn(ip).real
def ball(R):
    g=np.arange(-R-1,R+2)+0.5; G=np.array(np.meshgrid(g,g,g,indexing='ij')).reshape(3,-1).T
    return (G[np.sum(G**2,1)<=R*R]-0.5).astype(int)
for M in (96,160,224):
    Xr,Pr=XP_inf(offs3('NN'),M); out=[SC_region(Xr,Pr,ball(R),M) for R in (3,6)]
    print("NN M=%d: "%M+"  ".join("R=%d S=%.4f C/S=%.4f"%(R,S,C/S) for R,(S,C) in zip((3,6),out)),flush=True)
M=224; Rs=(3,4,5,6,7,8,9,10); res={}
for kd in ('NN','4th','face'):
    Xr,Pr=XP_inf(offs3(kd),M); res[kd]=[SC_region(Xr,Pr,ball(R),M) for R in Rs]
    print("%-5s M=%d "%(kd,M)+"  ".join("R=%d S=%.3f C/S=%.4f"%(R,S,C/S) for R,(S,C) in zip(Rs,res[kd])),flush=True)
    Rr=np.array(Rs,float); S=np.array([a for a,b in res[kd]]); C=np.array([b for a,b in res[kd]])
    for lo in (0,3):
        pS=np.polyfit(Rr[lo:],S[lo:],2); pC=np.polyfit(Rr[lo:],C[lo:],2)
        print("     quadratic fit R>=%d: S %.4f R^2, C %.4f R^2, ratio %.4f"%(Rs[lo],pS[0],pC[0],pC[0]/pS[0]))
    # fit with log term: a R^2 + b R + c + d ln R
    A=np.vstack([Rr**2,Rr,np.ones_like(Rr),np.log(Rr)]).T
    aS=np.linalg.lstsq(A,S,rcond=None)[0][0]; aC=np.linalg.lstsq(A,C,rcond=None)[0][0]; print("     with ln R term: ratio %.4f"%(aC/aS))
