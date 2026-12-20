"""Referee check A: independent normalisation of 2pi T_kk >= S'' + 6 S'^2 (c=1) on the same lattice
H = -1/2 sum c^dag c + h.c. (eps=-cos k, v_F=1). A CHIRAL thermal state (right movers k in (0,pi) thermal at
inverse temperature b, left movers in vacuum) must SATURATE the continuum QNEC:
  S_R(u) = (1/6) log sinh(pi u/b) + const  ->  S_R'' + 6 S_R'^2 = pi^2/(6 b^2) = 2 pi T_--,  T_-- = pi/(12 b^2).
Equal-time interval of length L has Delta x^- = L, so d/dlambda = d/dL with L in sites.
S_R(L) = S_chiral(L) - S_vac(L)/2 (left-mover vacuum half). T_-- = vacuum-subtracted lattice energy density
(no factor 1/2: only right movers are excited). Ratio must -> 1 for 1 << b << L."""
import numpy as np
N=20000; k=2*np.pi*np.arange(N)/N; k[k>=np.pi]-=2*np.pi; eps=-np.cos(k)
def corr_row(n):  # C(r)=<c^dag_0 c_r> = (1/N) sum n_k e^{ikr}
    return np.fft.ifft(n)  # sum_k n_k e^{+i k r}/N  (k ordering matches fft)
def S_int(c,L):
    i=np.arange(L); r=(i[None,:]-i[:,None])%N; z=np.linalg.eigvalsh(c[r]); z=z[(z>1e-17)&(z<1-1e-17)]
    return -np.sum(z*np.log(z)+(1-z)*np.log1p(-z))
nv=(np.abs(k)<np.pi/2).astype(float); cv=corr_row(nv)
if __name__=="__main__":
 for b in (10.,20.,40.):
     nc=nv.copy(); R=k>0; nc[R]=1/(np.exp(np.clip(b*eps[R],-700,700))+1); cc=corr_row(nc)
     T=np.sum(eps*(nc-nv))/N
     Ls=np.arange(int(3*b),int(3*b)+9)
     SR=np.array([S_int(cc,L)-S_int(cv,L)/2 for L in Ls])
     for d in (1,2):  # step in lambda (sites); d=2 avoids even/odd staggering
         i=4; Sp=(SR[i+d]-SR[i-d])/(2*d); Spp=(SR[i+d]-2*SR[i]+SR[i-d])/d**2
         print("beta=%4.0f step=%d  T_lat=%.4e  pi/(12b^2)=%.4e | (S''+6S'^2)/(2pi T) = %.4f   S''/(2piT)=%.3f"%(b,d,T,np.pi/(12*b*b),(Spp+6*Sp**2)/(2*np.pi*T),Spp/(2*np.pi*T)),flush=True)
