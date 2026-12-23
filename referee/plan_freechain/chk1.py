import sys; sys.path.insert(0,'/home/claude/gravity-from-entanglement/qnec/kick/step2')
import numpy as np
from common import *
w=int(sys.argv[1])
for eps in (1.0,-1.0,0.5):
    dS,Te,Tj=free_series(1.0,w,eps=eps)
    print(eps, 'maxTe',Te.max(),'minTe',Te.min(),'sum',Te.sum(), 'R',R_est(dS,Te,Tj,1.0,.5*(Te+Tj),th=0.3))
    np.save(f'/tmp/s_{w}_{eps}.npy',np.array([dS,Te,Tj]))
