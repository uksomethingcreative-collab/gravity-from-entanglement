"""Analysis per PLAN.md rev 1. Primary: 5-point + Richardson, cross term, th = 0.5; sigma rule as in the plan."""
import sys, os, glob, numpy as np
from est import R_est
from cft_control import ctrl
DEF=('e','j','mix'); v=1.0
def runR(w,eps,th,order=5,rich=True,cross=True):
    d=np.load('raw_w%d_eps%+.2f.npz'%(w,eps)); Sv=np.load('svac_w%d.npz'%w)['Sv']; rs=[]
    for i in range(4):
        dS,Te,Tj=d['dS%d'%i],d['Te%d'%i],d['Tj%d'%i]; W=0.5*(Te+Tj)
        rs.append(R_est(dS,Sv,Te,Tj,W,v,th,order,cross,rich))
    return {k:np.array([r[k] for r in rs]) for k in DEF}
ws=sorted({int(f.split('_w')[1].split('_')[0]) for f in glob.glob('raw_w*_eps*.npz')})
cc={}
print('w  eps   def | R-1 primary | w^2(R-1) | sigma: offs  th  5pt  cft | w^2 sigma | old estimator R-1 | no-cross R-1')
rows=[]
for w in ws:
    if w not in cc: cc[w]=ctrl(w,1.0,0.5,5,True)
    for eps in (1.0,-1.0,0.25,-0.25):
        if not os.path.exists('raw_w%d_eps%+.2f.npz'%(w,eps)): continue
        P=runR(w,eps,0.5); A=runR(w,eps,0.4); B=runR(w,eps,0.6); F=runR(w,eps,0.5,5,False)
        O=runR(w,eps,0.3,3,False,False); X=runR(w,eps,0.5,5,True,False)
        for k in DEF:
            r=P[k].mean()-1; s=[P[k].max()-P[k].min(), abs(A[k].mean()-B[k].mean())/2, abs(P[k].mean()-F[k].mean()), abs(cc[w])]
            sig=max(s); rows.append((w,eps,k,r,sig))
            print('%-3d %+5.2f %-3s | %+.6f | %+7.3f | %.1e %.1e %.1e %.1e | %6.3f | %+.5f | %+.5f'%(w,eps,k,r,w*w*r,*s,w*w*sig,O[k].mean()-1,X[k].mean()-1),flush=True)
np.save('rows.npy',np.array([(w,e,DEF.index(k),r,s) for w,e,k,r,s in rows]))
print('\neps-even and eps-odd parts of w^2(R-1), eps = +-1:')
for k in DEF:
    for w in ws:
        p=[r for r in rows if r[0]==w and r[1]==1.0 and r[2]==k]; m=[r for r in rows if r[0]==w and r[1]==-1.0 and r[2]==k]
        if p and m: print('  %-3s w=%-3d even %+.3f  odd %+.3f  (w^2 sigma %.3f)'%(k,w,w*w*(p[0][3]+m[0][3])/2,w*w*(p[0][3]-m[0][3])/2,w*w*max(p[0][4],m[0][4])))
