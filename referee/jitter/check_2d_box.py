"""Referee check 4c: 2D box-size dependence (Dirichlet L) of C/S and of the linear 'area-law slope' fit, NN and 4th-order,
plus fit-form sensitivity (a R + b vs a R + b + c/R vs a R + b + d ln R)."""
import numpy as np, sys
sys.path.insert(0,'/home/claude/gravity-from-entanglement/referee/jitter')
from check_stencils import offs2
def SC(XA,PA):
    w,v=np.linalg.eigh(XA); Xh=(v*np.sqrt(w))@v.T; nu=np.sqrt(np.clip(np.linalg.eigvalsh(Xh@PA@Xh),0,None)); n=nu-.5; n=n[n>1e-14]
    return np.sum((n+1)*np.log(n+1)-n*np.log(n)), np.sum(n*(n+1)*np.log((n+1)/n)**2)
radii=np.array([4,6,8,10,12,14,16],float)
for kd in ('NN','4th'):
    for L in (40,56,80):
        n=L*L; idx=np.arange(n).reshape(L,L); K=np.zeros((n,n))
        for (dx,dy),w in offs2(kd).items():
            for x in range(L):
                X=x+dx
                if not 0<=X<L: continue
                for y in range(L):
                    Y=y+dy
                    if 0<=Y<L: K[idx[x,y],idx[X,Y]]+=w
        K+=1e-7*np.eye(n); w,v=np.linalg.eigh(K); s=np.sqrt(np.clip(w,1e-12,None)); Xm=(v/s)@v.T/2; Pm=(v*s)@v.T/2; del v
        c=(L-1)/2; g=np.indices((L,L)).reshape(2,-1).T; d2=np.sum((g-c)**2,1); rows=[]
        for R in radii:
            sel=np.where(d2<=R*R)[0]; rows.append(SC(Xm[np.ix_(sel,sel)],Pm[np.ix_(sel,sel)]))
        S=np.array([r[0] for r in rows]); C=np.array([r[1] for r in rows])
        out="%-4s L=%d C/S: %s"%(kd,L," ".join("%.3f"%x for x in C/S))
        for name,cols in (('aR+b',[radii,np.ones_like(radii)]),('+c/R',[radii,np.ones_like(radii),1/radii]),('+dlnR',[radii,np.ones_like(radii),np.log(radii)])):
            A=np.vstack(cols).T; aS=np.linalg.lstsq(A,S,rcond=None)[0][0]; aC=np.linalg.lstsq(A,C,rcond=None)[0][0]
            out+=" | %s: S %.4f ratio %.3f"%(name,aS,aC/aS)
        print(out,flush=True)
