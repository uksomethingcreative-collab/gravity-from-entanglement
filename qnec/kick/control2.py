import numpy as np, os
os.environ['NRING']='1602'
import free_kick as F
print("N = %d ring; R at the right-mover core vs w (eps = 1); single-site / even-only"%F.N)
for w in (8,12,16,24,32):
    o1,e,j=F.run(1.0,w,diffstep=1); o2,_,_=F.run(1.0,w,diffstep=2)
    print("  w=%2d | R(e) %.4f R(j) %.4f R(mix) %.4f | even-only %.4f %.4f %.4f"%(w,*[o1[k][0] for k in ('e','j','mix')],*[o2[k][0] for k in ('e','j','mix')]),flush=True)
