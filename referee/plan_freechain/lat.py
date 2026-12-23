import sys; sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
import numpy as np
from common import free_series
sys.path.insert(0,'/home/claude/gravity-from-entanglement/referee/plan_freechain'); from cft_est import R_est as Rc, series as cs
def Rl(dS,Te,Tj,th,key):
    T={'e':Te,'j':Tj,'mix':.5*(Te+Tj)}[key]
    return Rc(dS,T,th)
w=int(sys.argv[1]); eps=float(sys.argv[2])
res={k:{th:[] for th in (0.05,0.3,0.5)} for k in ('e','j','mix')}
for o in (0,.25,.5,.75):
    dS,Te,Tj=free_series(1.0,w,eps=eps,offset=o)
    for k in res:
        for th in res[k]: res[k][th].append(Rl(dS,Te,Tj,th,k))
for th in (0.05,0.3,0.5):
    cf=np.mean([Rc(*cs(w,eps,2.0,o),th) for o in (0,.5,1,1.5)])-1
    print(f'w={w} eps={eps:+} th={th}: CFT-est err {cf:+.5f} | lattice R-1 e/j/mix '+' '.join(f'{np.mean(res[k][th])-1:+.5f}' for k in res)+' | residual (lat-CFTest)*w^2 '+' '.join(f'{(np.mean(res[k][th])-1-cf)*w*w:+.2f}' for k in res),flush=True)
