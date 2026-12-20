"""Referee check C: (i) where is the sigma=24 two-endpoint negative gap; (ii) even/odd staggering of S and T;
(iii) core R vs q*sigma (author claims R ~ 1/(q sigma))."""
import numpy as np, sys
sys.path.insert(0,'.')
import check_pipeline as cp
N=802
# (i)+(ii)
for sig in (12,24):
    for mode in ('two','one'):
        Tm,Sp,Spp=cp.run(N,0.3,sig,mode=mode)
        if mode=='one': Tm=Tm+(np.pi/N)**2/6/(2*np.pi)
        gap=2*np.pi*Tm-Spp-6*Sp**2; i=np.argmin(gap)
        # staggering: compare R at neighbouring steps in core
        R=(Spp+6*Sp**2)/(2*np.pi*Tm); c=np.argmax(Tm)
        print("sigma=%d %s: min gap %+.2e at step %d (T/Tmax=%.1e, of %d steps); core R at steps c-3..c+3:"%(sig,mode,gap[i],i+1,Tm[i]/Tm.max(),len(Tm)+2)," ".join("%.3f"%x for x in R[c-3:c+4]),flush=True)
# (iii)
print("core median R (T>0.1Tmax), two-endpoint, stride 1, and q*sigma*R")
for q in (0.15,0.3,0.6):
    for sig in (8,16,32):
        Tm,Sp,Spp=cp.run(N,q,sig,mode='two',steps=200 if sig<32 else 260)
        R=(Spp+6*Sp**2)/(2*np.pi*Tm); m=Tm>0.1*Tm.max(); r=np.median(R[m])
        # also energy-weighted R = int(S''+6S'^2)/int(2piT) over the core
        rw=np.sum((Spp+6*Sp**2)[m])/np.sum(2*np.pi*Tm[m])
        print(" q=%.2f sigma=%2d  medianR=%.3f  q*sigma*R=%.2f  weightedR=%.3f"%(q,sig,r,q*sig*r,rw),flush=True)
