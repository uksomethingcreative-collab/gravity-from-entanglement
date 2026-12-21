import numpy as np, free_kick as F
print("Free control: R at the right-mover core (median over T > 0.5 Tmax) vs kick width w; single-site / even-only differences")
print("  eps   w  |   R(e)    R(j)    R(mix)  | even-only: R(e)  R(j)  R(mix)")
rows=[]
for eps in (1.0,2.0):
    for w in (4,6,8,12,16,24):
        o1,e,j=F.run(eps,w,diffstep=1); o2,_,_=F.run(eps,w,diffstep=2)
        r1=[o1[k][0] for k in ('e','j','mix')]; r2=[o2[k][0] for k in ('e','j','mix')]
        rows.append((eps,w,*r1)); print("  %.1f %3d  | %.4f  %.4f  %.4f  | %.4f  %.4f  %.4f   (sum e %.1e, sum j %.1e)"%(eps,w,*r1,*r2,e.sum(),j.sum()),flush=True)
rows=np.array(rows)
for eps in (1.0,2.0):
    m=rows[:,0]==eps; w=rows[m,1]
    for i,name in ((2,'e'),(3,'j'),(4,'mix')):
        y=np.abs(1-rows[m,i]); ok=(w>=8)&(y>0)
        p=np.polyfit(np.log(w[ok]),np.log(y[ok]),1)
        print("  eps=%.1f  |R-1| ~ w^%.2f  (%s, w>=8)"%(eps,p[0],name))
