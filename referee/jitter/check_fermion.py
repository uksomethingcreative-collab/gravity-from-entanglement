"""Referee check 3: 1+1D free fermions at half filling, infinite chain (Toeplitz C_ij = sin(pi(i-j)/2)/(pi(i-j))),
versus the open N=1200 chain of capacity.py. Fit S, C = a ln l + b (+ c/l^2 corrections) over growing windows."""
import numpy as np
from scipy.linalg import toeplitz
def SC(z):
    z=np.clip(z,1e-15,1-1e-15); return -np.sum(z*np.log(z)+(1-z)*np.log(1-z)), np.sum(z*(1-z)*np.log((1-z)/z)**2)
ls=np.array([16,32,64,128,256,512,1024,2048]); S=[];C=[]
for l in ls:
    r=np.arange(l); r[0]=1; c=np.sin(np.pi*r/2)/(np.pi*r); c[0]=0.5
    s,cc=SC(np.linalg.eigvalsh(toeplitz(c))); S.append(s); C.append(cc); print("l=%5d S %.5f C %.5f C/S %.4f"%(l,s,cc,cc/s),flush=True)
S=np.array(S); C=np.array(C)
for i in range(len(ls)-1):
    dl=np.log(ls[i+1]/ls[i]); print("  local slope l=%d->%d: S %.4f  C %.4f"%(ls[i],ls[i+1],(S[i+1]-S[i])/dl,(C[i+1]-C[i])/dl))
print("  fit l=32..256 (as capacity.py): S %.4f C %.4f"%(np.polyfit(np.log(ls[1:5]),S[1:5],1)[0],np.polyfit(np.log(ls[1:5]),C[1:5],1)[0]))
print("  fit l=256..2048: S %.4f C %.4f (1/3 = 0.3333)"%(np.polyfit(np.log(ls[4:]),S[4:],1)[0],np.polyfit(np.log(ls[4:]),C[4:],1)[0]))
# the open chain of capacity.py: finite-size CFT form for interval centred in open chain is not simply ln l
N=1200; H=-(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); e,u=np.linalg.eigh(H); Cm=u[:,e<0]@u[:,e<0].T
for l in (32,64,128,256,512):
    s=np.arange(N//2-l//2,N//2-l//2+l); a=SC(np.linalg.eigvalsh(Cm[np.ix_(s,s)])); print("  open N=1200 l=%d: S %.5f C %.5f"%(l,*a))
