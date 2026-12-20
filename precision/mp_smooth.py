"""Smooth particle: one-particle state created by a Gaussian-smeared field, |1> ~ sum_i phi_i x_i |0>, phi_i = exp(-r_i^2/(2 sigma^2))
centred in the box. Exact delta<K_B> in mpmath from the lattice's exact sine modes (separable, so the smearing is cheap), and the local
(Bisognano-Wichmann) prediction with the improved energy density, computed in double from the same analytic modes."""
import mpmath as mp, numpy as np, sys, time, itertools
L,R,m2f,sig,dps=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); mp.mp.dps=dps; m2=mp.mpf(m2f); c=L//2
t0=time.time()
S=[[mp.sqrt(mp.mpf(2)/(L+1))*mp.sin(mp.pi*a*(i+1)/(L+1)) for i in range(L)] for a in range(1,L+1)]
lam1=[2-2*mp.cos(mp.pi*a/(L+1)) for a in range(1,L+1)]
modes=list(itertools.product(range(L),repeat=3)); om=[mp.sqrt(lam1[a]+lam1[b]+lam1[cc]+m2) for a,b,cc in modes]
phi1=[mp.exp(-mp.mpf((x-c)**2)/(2*mp.mpf(sig)**2)) for x in range(L)]
proj1=[mp.fsum(phi1[x]*S[a][x] for x in range(L)) for a in range(L)]          # sum_x phi(x) sin-mode
f=[proj1[a]*proj1[b]*proj1[cc]/mp.sqrt(2*om[k]) for k,(a,b,cc) in enumerate(modes)]
nf=mp.sqrt(mp.fsum(x*x for x in f)); f=[x/nf for x in f]; E=mp.fsum(om[k]*f[k]**2 for k in range(len(modes)))
sites=[s for s in itertools.product(range(L),repeat=3) if (s[0]-c)**2+(s[1]-c)**2+(s[2]-c)**2<=R*R]; nb=len(sites)
V=[[S[a][s[0]]*S[b][s[1]]*S[cc][s[2]] for a,b,cc in modes] for s in sites]
inv2w=[1/(2*w) for w in om]; halfw=[w/2 for w in om]
X=mp.matrix(nb,nb); P=mp.matrix(nb,nb)
for i in range(nb):
    for j in range(i,nb):
        X[i,j]=X[j,i]=mp.fsum(V[i][k]*V[j][k]*inv2w[k] for k in range(len(modes))); P[i,j]=P[j,i]=mp.fsum(V[i][k]*V[j][k]*halfw[k] for k in range(len(modes)))
g=mp.matrix([mp.fsum(V[i][k]*f[k]/mp.sqrt(2*om[k]) for k in range(len(modes))) for i in range(nb)])
h=mp.matrix([mp.fsum(V[i][k]*f[k]*mp.sqrt(om[k]/2) for k in range(len(modes))) for i in range(nb)])
print("L=%d R=%d m2=%s sigma=%s: E=%s (%.0fs)"%(L,R,m2f,sig,mp.nstr(E,7),time.time()-t0),flush=True)
ex,Ux=mp.eigsy(X); Xh=Ux*mp.diag([mp.sqrt(e) for e in ex])*Ux.T; Xmh=Ux*mp.diag([1/mp.sqrt(e) for e in ex])*Ux.T
nu2,U=mp.eigsy(Xh*P*Xh); nu=[mp.sqrt(x) for x in nu2]; eps=[mp.log((n+mp.mpf(1)/2)/(n-mp.mpf(1)/2)) for n in nu]
a_=mp.diag([mp.sqrt(n) for n in nu])*U.T*Xmh*g; b_=(Xh*U*mp.diag([1/mp.sqrt(n) for n in nu])).T*h
dK=mp.fsum(eps[k]*(a_[k]**2+b_[k]**2) for k in range(nb))
# local prediction in double from the same analytic modes
n=L**3; Sd=np.array([[float(x) for x in row] for row in S]); omd=np.array([float(w) for w in om]); fd=np.array([float(x) for x in f])
md=np.array(modes); Vall=Sd[md[:,0]][:,:,None,None]*Sd[md[:,1]][:,None,:,None]*Sd[md[:,2]][:,None,None,:]; Vall=Vall.reshape(len(modes),n).T
gd=Vall@(fd/np.sqrt(2*omd)); hd=Vall@(fd*np.sqrt(omd/2)); dXd=2*np.outer(gd,gd); dPd=2*np.outer(hd,hd)
idx=np.arange(n).reshape(L,L,L); xyz=np.array(np.unravel_index(np.arange(n),(L,L,L))).T
K=np.zeros((n,n)); K[np.arange(n),np.arange(n)]=6
for ax in range(3):
    aa=np.take(idx,range(L-1),axis=ax).ravel(); bb=np.take(idx,range(1,L),axis=ax).ravel(); K[aa,bb]=-1; K[bb,aa]=-1
nbr=[np.nonzero(K[i]<0)[0] for i in range(n)]
deps=np.array([0.5*dPd[i,i]+0.25*sum(dXd[i,i]+dXd[j,j]-2*dXd[i,j] for j in nbr[i])+0.5*(6-len(nbr[i]))*dXd[i,i]+0.5*m2f*dXd[i,i] for i in range(n)])
deps_imp=deps+(K@np.diag(dXd))/6
r=np.linalg.norm(xyz-c,axis=1); s=np.nonzero(r<=R+1e-9)[0]; Reff=(3*len(s)/(4*np.pi))**(1/3); beta=(Reff**2-r[s]**2)/(2*Reff)
pred=2*np.pi*np.sum(beta*deps_imp[s]); inside=deps[s].sum()/deps.sum()
print("exact delta<K> = %.4f | local (improved) %.4f | ratio %.3f | fraction of energy inside the ball %.3f (%.0fs)"%(float(dK),pred,float(dK)/pred,inside,time.time()-t0))
