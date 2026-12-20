"""Referee check 2: symplectic eigenvalues. Code route: nu = sqrt|Re eig(X_A P_A)| (non-symmetric), n clipped at 1e-15.
Careful route: nu^2 = eigvalsh(X_A^{1/2} P_A X_A^{1/2}) (symmetric, positive). Also: how much of C sits in near-pure modes,
and what spurious n from round-off could contribute."""
import numpy as np, sys
R0='/home/claude/gravity-from-entanglement'; sys.path[:0]=[R0+'/jitter',R0]
from emergent import lap, ground
def SC(n):
    n=n[n>0]; return np.sum((n+1)*np.log(n+1)-n*np.log(n)), np.sum(n*(n+1)*np.log((n+1)/n)**2)
def routes(XA,PA):
    nu1=np.sqrt(np.abs(np.linalg.eigvals(XA@PA).real))
    w,v=np.linalg.eigh(XA); Xh=(v*np.sqrt(w))@v.T; nu2=np.sqrt(np.clip(np.linalg.eigvalsh(Xh@PA@Xh),0,None))
    return np.sort(nu1),np.sort(nu2)
for dim,L,R,mass in ((2,48,16,1e-6),(3,20,6,1e-6)):
    K,_=lap(L,dim); K+=mass*np.eye(L**dim); X,P=ground(K)
    g=np.indices((L,)*dim).reshape(dim,-1).T; c=(L-1)/2; s=np.where(np.sum((g-c)**2,1)<=R*R)[0]
    nu1,nu2=routes(X[np.ix_(s,s)],P[np.ix_(s,s)])
    print("%dD L=%d R=%d, %d modes: max|nu1-nu2| = %.2e"%(dim,L,R,len(s),np.max(np.abs(nu1-nu2))))
    for name,nu in (('eig(XP)',nu1),('sym',nu2)):
        for clip in (1e-15,1e-12,1e-10):
            n=np.clip(nu-0.5,clip,None); S,C=SC(n); print("   %-8s clip %.0e: S %.8f  C %.8f  C/S %.6f"%(name,clip,S,C,C/S))
        n=nu-0.5; print("   %-8s min n %.2e, #modes n<1e-8: %d, #n<0: %d"%(name,n.min(),np.sum(n<1e-8),np.sum(n<0)))
    n=np.clip(nu2-0.5,1e-300,None); S,C=SC(n)
    for t in (1e-2,1e-4,1e-6):
        m=n<t; s_,c_=SC(n[m]); print("   modes with n<%g: %d, share of S %.4f, share of C %.4f"%(t,m.sum(),s_/S,c_/C))
# mpmath check on radial chain (N=120, sphere n=30) for l=0 and l=300 (near-pure modes)
import mpmath as mp
mp.mp.dps=40; N=120; nsp=30
def mode(l,hp):
    j=np.arange(1,N+1,dtype=float)
    if hp:
        K=mp.zeros(N,N)
        for i in range(N):
            jj=mp.mpf(i+1); K[i,i]=((jj+mp.mpf(1)/2)**2+(jj-mp.mpf(1)/2)**2)/jj**2+mp.mpf(l*(l+1))/jj**2
            if i==0: K[i,i]=mp.mpf(9)/4+l*(l+1)
            if i<N-1: K[i,i+1]=K[i+1,i]=-(jj+mp.mpf(1)/2)**2/(jj*(jj+1))
        w,v=mp.eigsy(K); X=mp.zeros(N,N); P=mp.zeros(N,N)
        for a in range(N):
            for b in range(a,N):
                X[a,b]=X[b,a]=sum(v[a,k]*v[b,k]/mp.sqrt(w[k]) for k in range(N))/2 if a<nsp and b<nsp else 0
                P[a,b]=P[b,a]=sum(v[a,k]*v[b,k]*mp.sqrt(w[k]) for k in range(N))/2 if a<nsp and b<nsp else 0
        XA=X[:nsp,:nsp]; PA=P[:nsp,:nsp]; wx,vx=mp.eigsy(XA); Xh=vx*mp.diag([mp.sqrt(t) for t in wx])*vx.T
        e,_=mp.eigsy(Xh*PA*Xh); nu=[mp.sqrt(t) for t in e]; S=C=mp.mpf(0)
        for x in nu:
            n=x-mp.mpf(1)/2
            if n>0: S+=(n+1)*mp.log(n+1)-n*mp.log(n); C+=n*(n+1)*mp.log((n+1)/n)**2
        return float(S),float(C),float(min(nu)-mp.mpf(1)/2)
    d=((j+.5)**2+(j-.5)**2)/j**2+l*(l+1)/j**2; d[0]=2.25+l*(l+1); o=-(j[:-1]+.5)**2/(j[:-1]*(j[:-1]+1))
    K=np.diag(d)+np.diag(o,1)+np.diag(o,-1); X,P=ground(K)
    nu=np.sqrt(np.abs(np.linalg.eigvals(X[:nsp,:nsp]@P[:nsp,:nsp]).real)); n=np.clip(nu-.5,1e-15,None)
    return np.sum((n+1)*np.log(n+1)-n*np.log(n)), np.sum(n*(n+1)*np.log((n+1)/n)**2), (nu-.5).min()
for l in (0,30,300,1500):
    a=mode(l,False); b=mode(l,True)
    print("radial l=%4d: float64 S %.6e C %.6e (min n %.1e) | mpmath40 S %.6e C %.6e (min n %.1e)"%(l,a[0],a[1],a[2],b[0],b[1],b[2]),flush=True)
