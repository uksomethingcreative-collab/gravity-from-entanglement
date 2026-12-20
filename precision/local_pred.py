"""Local (Bisognano-Wichmann) prediction 2 pi sum beta delta eps for the same lattice/ball/particle as mp_check.py, with the plain
and the conformally improved (xi = 1/6) energy density, compared with the exact extended-precision delta<K>."""
import numpy as np, sys
L,R,m2,dK_exact=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); c=L//2; n=L**3
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
K=np.zeros((n,n)); K[np.arange(n),np.arange(n)]=6
for ax in range(3):
    a=np.take(idx,range(L-1),axis=ax).ravel(); b=np.take(idx,range(1,L),axis=ax).ravel(); K[a,b]=-1; K[b,a]=-1
w2,v=np.linalg.eigh(K+np.eye(n)*m2); w=np.sqrt(w2)
ic=idx[c,c,c]; f=v[ic]/np.sqrt(2*w); f/=np.linalg.norm(f); g=v@(f/np.sqrt(2*w)); h=v@(f*np.sqrt(w/2))
dX=2*np.outer(g,g); dP=2*np.outer(h,h); nbr=[np.nonzero(K[i]<0)[0] for i in range(n)]
deps=np.array([0.5*dP[i,i]+0.25*sum(dX[i,i]+dX[j,j]-2*dX[i,j] for j in nbr[i])+0.5*(6-len(nbr[i]))*dX[i,i]+0.5*m2*dX[i,i] for i in range(n)])
deps_imp=deps+(K@np.diag(dX))/6
r=np.linalg.norm(xyz-c,axis=1); s=np.nonzero(r<=R+1e-9)[0]; Reff=(3*len(s)/(4*np.pi))**(1/3); beta=(Reff**2-r[s]**2)/(2*Reff)
for name,d in (("plain",deps),("improved",deps_imp)):
    pred=2*np.pi*np.sum(beta*d[s]); print("L=%d R=%d: local prediction (%s) %.4f | exact %.4f | ratio exact/local %.3f"%(L,R,name,pred,dK_exact,dK_exact/pred))
