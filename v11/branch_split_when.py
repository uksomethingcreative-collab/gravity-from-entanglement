"""When do two branches of geometry split for good?  Law version: each branch carries its own field state (gravitational dressing).
Toy: massless scalar field on a periodic 3D lattice (spacing a = size of the mass), coupling g with g^2 = 4 pi G (hbar = c = 1), so
static attraction = Newton. A mass m sits at x0 (branch L) or x0 + d (branch R).
 (1) Static: overlap of the two dressed ground states, |<L|R>| = exp(-D_static),
     D_static = (g^2/4) sum_k |drho_k|^2 / omega_k^3 = pi (m/m_P)^2 S(d), S(d) = sum_k 2(1 - cos k_x d)/omega_k^3 / N.
     This is how different the two geometries are while the branches are apart.
 (2) Dynamic: split, hold for H, recombine; each ramp is a smooth sin^2 lasting tau. What is left is radiation; the irreversible
     decoherence is D_dyn = sum_k w_k |I_k|^2, with w_k the static weights and I_k = integral of s'(t) e^{i omega t}.
     tau -> 0 gives about 2 D_static; slow ramps give D_dyn -> 0, so the branches can recombine.
Caveats: a scalar radiates from its dipole; gravity radiates only from its quadrupole, so this overestimates radiation. The
Newtonian part of real gravity is a constraint (fixed by where the matter is), not a free field, so (1) is an upper-bound
picture of how much 'which branch' information the geometry holds."""
import numpy as np
L=64; N=L**3
k=2*np.pi*np.fft.fftfreq(L); kx,ky,kz=np.meshgrid(k,k,k,indexing='ij')
w2=4*(np.sin(kx/2)**2+np.sin(ky/2)**2+np.sin(kz/2)**2); w2[0,0,0]=np.inf; om=np.sqrt(w2)
print("(1) static: D_static = pi (m/m_P)^2 S(d)")
Ss={}
for d in (1,2,4,8,16):
    S=np.sum(2*(1-np.cos(kx*d))/om**3)/N; Ss[d]=S
    print("   d = %2d a:  S = %.4f"%(d,S))
ds=np.array([4,8,16]); sl=np.polyfit(np.log(ds),[Ss[x] for x in ds],1)[0]
print("   S grows like %.3f ln d (continuum: 1/(2 pi^2) * 2 = %.3f)"%(sl,1/np.pi**2))
print("(2) dynamic, d = 8: irreversible part after split-hold-recombine (hold H = 200)")
d=8; wk=(2*(1-np.cos(kx*d))/om**3/N).ravel(); omf=om.ravel(); m=np.isfinite(omf); wk,omf=wk[m],omf[m]
H=200.0
for tau in (0.1,1,4,16,64):
    t=np.linspace(0,tau,300); sp=(np.pi/(2*tau))*np.sin(np.pi*t/tau)
    J=np.trapezoid(sp[None,:]*np.exp(1j*omf[:,None]*t[None,:]),t,axis=1) if hasattr(np,'trapezoid') else np.trapz(sp[None,:]*np.exp(1j*omf[:,None]*t[None,:]),t,axis=1)
    I=J*(1-np.exp(1j*omf*(tau+H)))
    print("   ramp tau = %5.1f:  D_dyn / D_static = %.4f"%(tau,np.sum(wk*np.abs(I)**2)/np.sum(wk)))
mP=2.176e-8
for name,mass in (("BMV bead 1e-14 kg",1e-14),("Planck mass",mP),("1 mg",1e-6)):
    print("   %-18s (m/m_P)^2 = %.1e"%(name,(mass/mP)**2))
