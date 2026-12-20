# Claim 3: (i) single-radius family on the same Dirichlet box; (ii) Fourier transform of beta kernel; (iii) periodic box single radius
import numpy as np, time
from scipy.special import spherical_jn
from scipy.optimize import brentq
# (ii) continuum FT of beta(r)=(R^2-r^2)/(2R) on ball: F(k) = 4pi Int beta r^2 j0(kr) dr  = (4pi R^2/k^2) * j2(kR) * ... check numerically
R=1.0
ks=np.linspace(0.1,20,2000)
from scipy import integrate
F=np.array([integrate.quad(lambda r: 4*np.pi*(R*R-r*r)/(2*R)*r*r*np.sinc(k*r/np.pi),0,R)[0] for k in ks])
z=[brentq(lambda x: spherical_jn(2,x),a,a+1) for a in (5,8.5,11.5)]
print("continuum: beta-kernel FT ~ j2(kR)/k^2; sign changes of F at kR =",np.round(ks[np.nonzero(np.diff(np.sign(F)))[0]],2)," j2 zeros",np.round(z,2))
print("  check F/(4pi R^2 j2(kR)/k^2):",np.round(F[[100,500,1500]]/(4*np.pi*R*R*spherical_jn(2,ks[[100,500,1500]]*R)/ks[[100,500,1500]]**2),4))
# (iii) periodic L^3 lattice, single radius R: eigenvalues of circulant convolution = DFT of lattice kernel
for L,Rr in ((15,6),(15,3),(40,6)):
    g=np.arange(L); g=np.minimum(g,L-g); X,Y,Z=np.meshgrid(g,g,g,indexing='ij'); r=np.sqrt(X**2+Y**2+Z**2)
    ker=np.where(r<=Rr+1e-9,(Rr*Rr-r*r)/(2*Rr),0.0); ev=np.fft.fftn(ker).real
    print("periodic L=%d R=%d: min|eig|/max = %.2e, #eigs with |eig|<1e-2*max: %d of %d"%(L,Rr,np.abs(ev).min()/np.abs(ev).max(),(np.abs(ev)<1e-2*np.abs(ev).max()).sum(),L**3))
# (i) the authors' Dirichlet box, single radius 6 only, and single radius 7 only
L=15; c=L//2; n=L**3
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
K=np.zeros((n,n)); K[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); K[a,b]=-1; K[b,a]=-1
s=np.zeros(n); s[idx[c,c,c]]=4*np.pi
exact=np.linalg.solve(K,s)
for Rr in (6,7,3):
    t=time.time()
    C=np.array([np.where(np.linalg.norm(xyz-x0,axis=1)<=Rr+1e-9,(Rr*Rr-np.linalg.norm(xyz-x0,axis=1)**2)/(2*Rr),0) for x0 in xyz])
    sv=np.linalg.svd(C,compute_uv=False)
    M=C@K@C.T; lamb=np.linalg.lstsq(M,C@s,rcond=1e-10)[0]; u=-K@C.T@lamb; psi=-np.linalg.solve(K,u)
    p=np.array([psi[idx[c+r,c,c]] for r in range(1,7)])/np.array([exact[idx[c+r,c,c]] for r in range(1,7)])
    print("Dirichlet L=15 single radius %d: cond(C)=%.1e, psi/psi_Poisson r=1..6: %s, max rel err %.1e (%.0fs)"%(Rr,sv[0]/sv[-1],np.round(p,4),np.abs(psi-exact).max()/np.abs(exact).max(),time.time()-t),flush=True)
