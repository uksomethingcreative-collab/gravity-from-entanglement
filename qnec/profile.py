import numpy as np
from qnec_ff import run
for q,sig in ((0.3,8),(0.3,16),(0.15,32)):
    r=run(q,sig); T=r['T']; R=(r['Spp']+6*r['Sp']**2); sat=np.where(2*np.pi*T>1e-6*2*np.pi*T.max(),R/(2*np.pi*T),np.nan)
    i=np.nanargmax(sat); im=np.argmin(r['gap'])
    print("q=%.2f sigma=%d: max saturation ratio (S''+6S'^2)/(2pi T) = %.3f at step %d (T/Tmax=%.2e); weak-form max S''/(2pi T) = %.3f"%(q,sig,sat[i],i,T[i]/T.max(),np.nanmax(np.where(np.isnan(sat),np.nan,r['Spp']/(2*np.pi*T)))))
    print("   most negative gap at step %d: T=%.2e (T/Tmax %.1e) S''=%.2e gap=%.2e"%(im,T[im],T[im]/T.max(),r['Spp'][im],r['gap'][im]))
    print("   T around it:", " ".join("%.1e"%x for x in T[max(0,im-3):im+4]))
    print("   S'' around it:"," ".join("%.1e"%x for x in r['Spp'][max(0,im-3):im+4]))
