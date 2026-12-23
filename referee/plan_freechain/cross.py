import sys; sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
import numpy as np
from common import free_series, geometry, S_of
sys.path.insert(0,'/home/claude/gravity-from-entanglement/referee/plan_freechain'); from cft_est import R_est as Rc, series as cs
def svac_series(w):
    t0,nst,x0,N=geometry(1.0,w); xc0=int(x0+t0+5*w)
    H=-0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]; Cv=P0@P0.T
    return np.array([S_of(Cv,np.arange(xc0-n,N)) for n in range(nst)])
def Rx(S,Sv,T,th):
    def one(S,Sv,T):
        d=2; D=lambda X:(X[2*d:]-X[:-2*d])/(4*d); Sp=D(S); Svp=D(Sv); Spp=(S[2*d:]-2*S[d:-d]+S[:-2*d])/(4*d*d)
        T=T[d:-d]; a=T>th*T.max()
        return (Spp+6*Sp**2)[a].sum()/(2*np.pi*T[a].sum()), (Spp+6*Sp**2+12*Svp*Sp)[a].sum()/(2*np.pi*T[a].sum())
    pa=lambda x:0.5*(x[1:]+x[:-1]); a=one(S,Sv,T); b=one(pa(S),pa(Sv),pa(T)); return 0.5*(a[0]+b[0]),0.5*(a[1]+b[1])
th=0.5
for w in (8,12,16,24):
    Sv=svac_series(w); cf=np.mean([Rc(*cs(w,1.0,2.0,o),th) for o in (0,.5,1,1.5)])-1
    for eps in (1.0,-1.0):
        r=[];
        for o in (0,.25,.5,.75):
            dS,Te,Tj=free_series(1.0,w,eps=eps,offset=o); r.append(Rx(dS,Sv,.5*(Te+Tj),th))
        r=np.mean(r,0)-1
        print(f'w={w} eps={eps:+} mix th={th}: R-1 plain {r[0]:+.5f} with cross {r[1]:+.5f}; minus CFT-est err, x w^2: plain {(r[0]-cf)*w*w:+.2f} cross {(r[1]-cf)*w*w:+.2f}',flush=True)
