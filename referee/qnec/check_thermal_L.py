"""Referee check A2: is the ~1.3/beta^2 excess of R above 1 in the chiral thermal state an L-artifact? vary L/beta."""
import numpy as np
from check_thermal import N,k,eps,corr_row,S_int,nv,cv
for b in (6.,10.,20.):
    nc=nv.copy(); R=k>0; nc[R]=1/(np.exp(np.clip(b*eps[R],-700,700))+1); cc=corr_row(nc); T=np.sum(eps*(nc-nv))/N
    for mult in (3,6,10):
        L=int(mult*b); Ls=np.arange(L-2,L+3)
        SR=np.array([S_int(cc,l)-S_int(cv,l)/2 for l in Ls]); i=2
        for d in (1,2):
            Sp=(SR[i+d]-SR[i-d])/(2*d); Spp=(SR[i+d]-2*SR[i]+SR[i-d])/d**2
            print("beta=%3.0f L=%4d step=%d R=%.5f  (R-1)*beta^2=%.2f"%(b,L,d,(Spp+6*Sp**2)/(2*np.pi*T),((Spp+6*Sp**2)/(2*np.pi*T)-1)*b*b),flush=True)
