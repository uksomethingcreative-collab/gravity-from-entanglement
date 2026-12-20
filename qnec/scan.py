"""QNEC saturation profile vs packet width: is the tail violation a lattice-scale effect?
For each packet: saturation ratio R = (S'' + 6 S'^2)/(2 pi T) binned by how far into the tail (T/Tmax), and the local length scale
of the energy profile l_loc = T/|dT/dx| (in sites) where R is largest."""
import numpy as np
from qnec_ff import run
print(" q    sigma | max R  (T/Tmax there, l_loc sites) | R median in core (T>0.1Tmax) | R max for T/Tmax in [1e-2,1e-1] [1e-4,1e-2] [1e-6,1e-4]")
for q in (0.3,):
    for sig in (4,6,8,12,16,24):
        r=run(q,sig,steps=200); T=r['T']; Rr=r['Spp']+6*r['Sp']**2; Tm=T.max()
        ok=T>1e-7*Tm; R=np.where(ok,Rr/(2*np.pi*np.where(ok,T,1)),np.nan)
        i=np.nanargmax(R); dT=np.gradient(T)/2.0; lloc=abs(T[i]/dT[i])/1.0 if dT[i]!=0 else np.inf
        core=np.nanmedian(R[T>0.1*Tm])
        def band(a,b):
            m=(T>a*Tm)&(T<=b*Tm); return np.nanmax(R[m]) if m.any() else np.nan
        print("%.2f %5d | %.3f (%.1e, %.1f) | %.3f | %.3f %.3f %.3f"%(q,sig,R[i],T[i]/Tm,lloc,core,band(1e-2,1e-1),band(1e-4,1e-2),band(1e-6,1e-4)),flush=True)
