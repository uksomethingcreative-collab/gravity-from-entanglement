"""Follow-up from the literature check: with recoil (centre of mass fixed) the source difference has no dipole. Real gravity
radiates from the quadrupole. Compare slow-ramp tails: dipole (no recoil: one mass moves by d) vs recoil (the mass and an
equal 'lab' mass move +d/2 and -d/2). Expect (d/c tau)^2 vs (d/c tau)^4 in the radiated part."""
import numpy as np
L=64; N=L**3
k=2*np.pi*np.fft.fftfreq(L); kx,ky,kz=np.meshgrid(k,k,k,indexing='ij')
w2=4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2); w2[0,0,0]=np.inf; om=np.sqrt(w2)
d=8
src={'dipole (no recoil)':np.abs(1-np.exp(-1j*kx*d))**2,
     'recoil (quadrupole)':np.abs(np.exp(-1j*kx*d/2)+np.exp(1j*kx*d/2)-2)**2}
H=400.0; taus=(16,32,64,128)
for name,dr in src.items():
    wk=(dr/om**3/N).ravel(); o=om.ravel(); m=np.isfinite(o); wk,o=wk[m],o[m]
    Dst=np.sum(wk); vals=[]
    for tau in taus:
        t=np.linspace(0,tau,400); sp=(np.pi/(2*tau))*np.sin(np.pi*t/tau)
        J=np.trapezoid(sp[None,:]*np.exp(1j*o[:,None]*t[None,:]),t,axis=1)
        vals.append(np.sum(wk*np.abs(J*(1-np.exp(1j*o*(tau+H))))**2))
    sl=np.polyfit(np.log(taus),np.log(vals),1)[0]
    print("%-20s static S = %.4f | D_dyn/D_static at tau = %s: %s | tail ~ tau^%.1f"%(name,Dst,taus," ".join("%.1e"%(v/Dst) for v in vals),sl),flush=True)
