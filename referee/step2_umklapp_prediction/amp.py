import sys; sys.path.insert(0,'.')
import numpy as np, common as C
for D in (-0.5,0.5):
  v=C.vel(D)
  for w in (8,12):
    fS,fTe,fTj=C.free_series(v,w,eps=1.0); W=0.5*(fTe+fTj)
    gS,gTe,gTj=C.free_series(v,w,eps=v)
    for th in (0.3,):
      R1=C.R_est(fS,fTe,fTj,v,W,th); R2=C.R_est(gS,gTe,gTj,v,W,th)
      print('D %+.1f w %d th %.1f  R_free(eps=v)-R_free(eps=1) e/j/mix %+.5f %+.5f %+.5f   energy ratio %.3f'%(D,w,th,R2['e']-R1['e'],R2['j']-R1['j'],R2['mix']-R1['mix'],gTe.sum()/fTe.sum()),flush=True)
