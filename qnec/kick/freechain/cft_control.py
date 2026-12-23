"""Exact CFT data (saturating, R = 1 pointwise; referee/plan_freechain/cft_est.py series) through the revised estimator.
Pure estimator error. Sv = 0 (no vacuum slope in the CFT control), Te = Tj = T."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/gravity-from-entanglement/referee/plan_freechain'); from cft_est import series
from est import R_est
def ctrl(w,eps,th,order=5,rich=False):
    r=[]
    for o in (0,0.5,1.0,1.5):
        S,T=series(w,eps,2.0,o); r.append(R_est(S,0*S,T,T,T,1.0,th,order,cross=False,richardson=rich)['mix'])
    return np.mean(r)-1
if __name__=='__main__':
    for th in (0.4,0.5,0.6):
        for order,rich in ((3,False),(5,False),(3,True),(5,True)):
            print('th %.1f order %d rich %d: '%(th,order,rich)+' '.join('w%d %+.1e'%(w,ctrl(w,1.0,th,order,rich)) for w in (8,12,16,24,32,48)),flush=True)
