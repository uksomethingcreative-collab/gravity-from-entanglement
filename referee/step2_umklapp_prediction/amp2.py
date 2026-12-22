import sys; sys.path.insert(0,'.')
import numpy as np, common as C
from scipy.optimize import brentq
pa=lambda x:0.5*(x[1:]+x[:-1])
def den(E,W,th,d=2):
    E=E[d:-d]; W=W[d:-d]; a=W>th*W.max(); return E[a].sum()
for D,w,f in ((-0.5,8,'raw_D-0.50_w8_chi192_dt0.20_per4.npz'),(0.5,8,'raw_D+0.50_w8_chi192_dt0.20_per4.npz'),(-0.5,12,'raw_D-0.50_w12_chi192_dt0.20_per4.npz')):
    d=np.load(f); v=float(d['v']); W=0.5*(d['fTe']+d['fTj'])
    tgt=den(d['Te'],W,0.3)/den(d['fTe'],W,0.3)
    def ratio(eps):
        gS,gTe,gTj=C.free_series(v,w,eps=eps); return den(gTe,W,0.3)/den(d['fTe'],W,0.3)
    print(D,w,'TEBD/free window energy',round(tgt,4),' free eps=v:',round(ratio(v),4),flush=True)
    # find eps matching TEBD window energy
    lo,hi=(0.5,1.0) if tgt<1 else (1.0,1.6)
    e=brentq(lambda x:ratio(x)-tgt,lo,hi,xtol=1e-3)
    gS,gTe,gTj=C.free_series(v,w,eps=e); R1=C.R_est(d['fS'],d['fTe'],d['fTj'],v,W,0.3); R2=C.R_est(gS,gTe,gTj,v,W,0.3)
    print('   eps_match %.3f  R_free(eps_match)-R_free(1) e/j/mix %+.5f %+.5f %+.5f'%(e,R2['e']-R1['e'],R2['j']-R1['j'],R2['mix']-R1['mix']),flush=True)
