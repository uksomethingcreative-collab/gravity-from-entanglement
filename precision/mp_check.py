"""Extended-precision check of the particle's modular-energy change delta<K_B> (the referee's point 4).
Dirichlet L^3 lattice, mass m^2: eigenmodes are exact sine products, so X = K^{-1/2}/2, P = K^{1/2}/2 on the ball and the particle
vectors g, h are built directly in mpmath at high precision (no double-precision step). Then Williamson + modular energies in mpmath.
Compare: exact (mp), double precision with the clip used before, and the local (Bisognano-Wichmann) prediction 2 pi sum beta delta eps."""
import mpmath as mp, numpy as np, sys, time, itertools
mp.mp.dps=int(sys.argv[4]) if len(sys.argv)>4 else 40
L=int(sys.argv[1]); R=int(sys.argv[2]); m2=mp.mpf(sys.argv[3]); c=L//2
t0=time.time()
S=[[mp.sqrt(mp.mpf(2)/(L+1))*mp.sin(mp.pi*a*(i+1)/(L+1)) for i in range(L)] for a in range(1,L+1)]
lam1=[2-2*mp.cos(mp.pi*a/(L+1)) for a in range(1,L+1)]
modes=list(itertools.product(range(L),repeat=3))
om=[mp.sqrt(lam1[a]+lam1[b]+lam1[cc]+m2) for a,b,cc in modes]
sites=[s for s in itertools.product(range(L),repeat=3) if (s[0]-c)**2+(s[1]-c)**2+(s[2]-c)**2<=R*R]
nb=len(sites)
def vec(s): return [S[a][s[0]]*S[b][s[1]]*S[cc][s[2]] for a,b,cc in modes]
V=[vec(s) for s in sites]; vc=vec((c,c,c))
inv2w=[1/(2*w) for w in om]; halfw=[w/2 for w in om]
X=mp.matrix(nb,nb); P=mp.matrix(nb,nb)
for i in range(nb):
    for j in range(i,nb):
        xs=mp.fsum(V[i][k]*V[j][k]*inv2w[k] for k in range(len(modes))); ps=mp.fsum(V[i][k]*V[j][k]*halfw[k] for k in range(len(modes)))
        X[i,j]=X[j,i]=xs; P[i,j]=P[j,i]=ps
f=[vc[k]/mp.sqrt(2*om[k]) for k in range(len(modes))]; nf=mp.sqrt(mp.fsum(x*x for x in f)); f=[x/nf for x in f]
E=mp.fsum(om[k]*f[k]**2 for k in range(len(modes)))
g=[mp.fsum(V[i][k]*f[k]/mp.sqrt(2*om[k]) for k in range(len(modes))) for i in range(nb)]
h=[mp.fsum(V[i][k]*f[k]*mp.sqrt(om[k]/2) for k in range(len(modes))) for i in range(nb)]
print("L=%d R=%d m2=%s: %d ball sites, %d modes, E=%s (%.0fs)"%(L,R,m2,nb,len(modes),mp.nstr(E,8),time.time()-t0),flush=True)
ex,Ux=mp.eigsy(X)
Xh=Ux*mp.diag([mp.sqrt(e) for e in ex])*Ux.T; Xmh=Ux*mp.diag([1/mp.sqrt(e) for e in ex])*Ux.T
nu2,U=mp.eigsy(Xh*P*Xh); nu=[mp.sqrt(x) for x in nu2]
eps=[mp.log((n+mp.mpf(1)/2)/(n-mp.mpf(1)/2)) for n in nu]
gm=mp.matrix(g); hm=mp.matrix(h)
a=mp.diag([mp.sqrt(n) for n in nu])*U.T*Xmh*gm; b=(Xh*U*mp.diag([1/mp.sqrt(n) for n in nu])).T*hm
contrib=[eps[k]*(a[k]**2+b[k]**2) for k in range(nb)]
dK=mp.fsum(contrib)
order=sorted(range(nb),key=lambda k:-eps[k])
print("exact delta<K> = %s  (%.0fs)"%(mp.nstr(dK,8),time.time()-t0))
print("largest modular energies eps and their share of delta<K>:")
for k in order[:8]: print("   nu-1/2 = %s  eps = %s  share %.3f"%(mp.nstr(nu[k]-mp.mpf(1)/2,4),mp.nstr(eps[k],6),float(contrib[k]/dK)))
# double precision with the old clip, same inputs rounded to double
Xd=np.array(X.tolist(),dtype=float); Pd=np.array(P.tolist(),dtype=float); gd=np.array(g,dtype=float); hd=np.array(h,dtype=float)
for clip in (1e-14,1e-12,1e-10):
    e_,U_=np.linalg.eigh(Xd); Xh_=(U_*np.sqrt(e_))@U_.T; Xmh_=(U_/np.sqrt(e_))@U_.T
    n2,Uu=np.linalg.eigh(Xh_@Pd@Xh_); nn=np.sqrt(np.clip(n2,0.25+clip,None)); ee=np.log((nn+.5)/(nn-.5))
    aa=(np.sqrt(nn)[:,None]*Uu.T@Xmh_)@gd; bb=(Xh_@Uu/np.sqrt(nn)).T@hd
    print("double precision, clip %.0e: delta<K> = %.4f"%(clip,np.sum(ee*(aa**2+bb**2))))
# local (BW) prediction with the canonical and the improved energy density, computed in double from the exact full-lattice g, h
np.save("mp_ball_%d_%d.npy"%(L,R),np.array([float(dK),float(E)]))
