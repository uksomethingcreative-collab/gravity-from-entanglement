"""Step-2 re-analysis with the corrected estimator (NOTES.md, deviation of 23 Dec 2026 12:15).
dR_m = R_TEBD - R_free(eps = v), both through ../freechain/est.py with each chain's own vacuum profile Sv.
Usage: python3 reanalyse.py   (prints a table; writes reanalysis_output.txt via tee)"""
import sys, os, numpy as np
sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/freechain')
sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
from est import R_est
import common as C
DEF=('e','j','mix'); TH=(0.4,0.5,0.6)
_free={}
def free_ref(v,w):
    if (v,w) not in _free:
        dS,Te,Tj=C.free_series(v,w,eps=v)
        t0,nst,x0,N=C.geometry(v,w); xc0=int(x0+v*t0+5*w)
        H=-0.5*(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); ev,V=np.linalg.eigh(H); P0=V[:,:N//2]; Cv=P0@P0.T
        Sv=np.array([C.S_of(Cv,np.arange(xc0-n,N)) for n in range(nst)])
        _free[(v,w)]=(dS,Sv,Te,Tj)
    return _free[(v,w)]
def dRm(tag,D,w,th,rich=True):
    f='raw_%s.npz'%tag
    if not os.path.exists(f): return None
    d=np.load(f); v=float(d['v']); Sv=np.load('svac_D%+.2f_w%d.npz'%(D,w))['Sv']
    W=0.5*(d['fTe']+d['fTj'])
    if D==0.0:   # null: free reference at eps = 1 (v = 1), as pre-registered
        fdS,fSv,fTe,fTj=free_ref(1.0,w)
    else: fdS,fSv,fTe,fTj=free_ref(v,w)
    Rt=R_est(d['S'],Sv,d['Te'],d['Tj'],W,v,th,5,True,rich); Rf=R_est(fdS,fSv,fTe,fTj,W,v,th,5,True,rich)
    return {k:Rt[k]-Rf[k] for k in DEF}
for w in (8,12):
    null={th:dRm('D+0.00_w%d_chi192_dt0.20_per4'%w,0.0,w,th) for th in TH}
    for D in (-0.5,0.5):
        base='D%+.2f_w%d_chi192_dt0.20_per4'%(D,w)
        B={th:dRm(base,D,w,th) for th in TH}
        if B[0.5] is None: continue
        P=dRm(base,D,w,0.5,rich=False)
        V={nm:dRm(t,D,w,0.5) for nm,t in (('chi256','D%+.2f_w%d_chi256_dt0.20_per4'%(D,w)),('dt/2','D%+.2f_w%d_chi192_dt0.10_per8'%(D,w)))}
        for k in DEF:
            parts={'null':abs(null[0.5][k]) if null[0.5] else None,'th':abs(B[0.4][k]-B[0.6][k])/2,'5pt':abs(B[0.5][k]-P[k])}
            for nm,x in V.items(): parts[nm]=abs(x[k]-B[0.5][k]) if x else None
            got=[p for p in parts.values() if p is not None]; s=max(got); miss=[n for n,p in parts.items() if p is None]
            alt=' | dt/2 run itself %+.5f'%V['dt/2'][k] if V['dt/2'] else ''
            print('D=%+.1f w=%-2d %-3s dR_m %+.5f (th .4/.6: %+.5f/%+.5f) | '%(D,w,k,B[0.5][k],B[0.4][k],B[0.6][k])+
                  ' '.join('%s %s'%(n,'%.5f'%p if p is not None else '-') for n,p in parts.items())+
                  ' | sigma %.5f | %.1f sigma%s%s'%(s,abs(B[0.5][k])/s,'  (MISSING %s)'%','.join(miss) if miss else '',alt),flush=True)
    if null[0.5]: print('null w=%d dR (Delta=0 vs free eps=1): '%w+' '.join('%s %+.5f'%(k,null[0.5][k]) for k in DEF))
