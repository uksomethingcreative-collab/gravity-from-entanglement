"""Referee check 4: (a) stencil symbols: small-k expansion = k^2 (+ anisotropy), positivity, UV maximum.
(b) 3D: infinite-volume (periodic FFT, M^3, tiny mass) ground-state X,P for each stencil; balls R=3..10;
    compare with jitter/regulators3d.py (Dirichlet L=20, R<=6) to see finite-box and finite-R effects."""
import numpy as np, sys, time
def offs3(kind):
    o={}
    if kind=='NN':
        o[(0,0,0)]=6.
        for a in range(3):
            for s in (1,-1): e=[0,0,0]; e[a]=s; o[tuple(e)]=-1.
    if kind=='4th':
        o[(0,0,0)]=7.5
        for a in range(3):
            for s in (1,-1):
                e=[0,0,0]; e[a]=s; o[tuple(e)]=-4/3; e=[0,0,0]; e[a]=2*s; o[tuple(e)]=1/12
    if kind=='face':
        o[(0,0,0)]=4.
        for a in range(3):
            for s in (1,-1): e=[0,0,0]; e[a]=s; o[tuple(e)]=-1/3
        for a in range(3):
            for b in range(a+1,3):
                for s in (1,-1):
                    for t in (1,-1): e=[0,0,0]; e[a]=s; e[b]=t; o[tuple(e)]=-1/6
    return o
def offs2(kind):
    if kind=='NN': return {(0,0):4,(1,0):-1,(-1,0):-1,(0,1):-1,(0,-1):-1}
    if kind=='NNN': return {(0,0):10/3,(1,0):-2/3,(-1,0):-2/3,(0,1):-2/3,(0,-1):-2/3,(1,1):-1/6,(1,-1):-1/6,(-1,1):-1/6,(-1,-1):-1/6}
    if kind=='4th':
        o={(0,0):5.}
        for s in (1,-1): o[(s,0)]=-4/3; o[(0,s)]=-4/3; o[(2*s,0)]=1/12; o[(0,2*s)]=1/12
        return o
def symbol(o,k): return sum(w*np.cos(np.dot(k,np.array(d,float))) for d,w in o.items())
print("(a) symbols: omega^2(k)/k^2 at small k along axis / diagonal; min over BZ (k!=0) of omega^2/k^2; max omega^2")
rng=np.random.default_rng(0)
for dim,offs,kinds in ((2,offs2,('NN','NNN','4th')),(3,offs3,('NN','4th','face'))):
    for kd in kinds:
        o=offs(kd); print("  %dD %-5s sum of weights %.2e"%(dim,kd,sum(o.values())),end='')
        for dirn in (np.eye(dim)[0],np.ones(dim)/np.sqrt(dim)):
            k=1e-3*dirn; print("  w2/k2 %.6f"%(symbol(o,k)/1e-6),end='')
        ks=rng.uniform(-np.pi,np.pi,(20000,dim)); w2=np.array([symbol(o,k) for k in ks])
        print("  min w2/k2 %.3f  max w2 %.3f"%(np.min(w2/np.sum(ks**2,1)),w2.max()))
def XP_inf(o,M,m2):
    k=2*np.pi*np.fft.fftfreq(M); KK=np.meshgrid(k,k,k,indexing='ij'); w2=np.zeros((M,M,M))+m2
    for d,w in o.items(): w2+=w*np.cos(KK[0]*d[0]+KK[1]*d[1]+KK[2]*d[2])
    w=np.sqrt(w2); return np.fft.ifftn(1/(2*w)).real, np.fft.ifftn(w/2).real
def SC_region(Xr,Pr,pts,M):
    D=(pts[:,None,:]-pts[None,:,:])%M; XA=Xr[D[...,0],D[...,1],D[...,2]]; PA=Pr[D[...,0],D[...,1],D[...,2]]
    w,v=np.linalg.eigh(XA); Xh=(v*np.sqrt(w))@v.T; nu=np.sqrt(np.clip(np.linalg.eigvalsh(Xh@PA@Xh),0,None))
    n=np.clip(nu-.5,1e-300,None); n=n[n>1e-14]
    return np.sum((n+1)*np.log(n+1)-n*np.log(n)), np.sum(n*(n+1)*np.log((n+1)/n)**2)
print("(b) 3D infinite-volume balls (sites with |x-c|^2<=R^2, c at a half-integer point as in regulators3d.py)")
for M in (64,128):
    for kd in ('NN','4th','face'):
        Xr,Pr=XP_inf(offs3(kd),M,1e-8); out=[]
        for R in (3,4,5,6,8,10) if M==128 else (3,6):
            g=np.arange(-R-1,R+2)+0.5; G=np.array(np.meshgrid(g,g,g,indexing='ij')).reshape(3,-1).T
            pts=(G[np.sum(G**2,1)<=R*R]-0.5).astype(int); S,C=SC_region(Xr,Pr,pts,M); out.append((R,len(pts),S,C))
        print("  M=%3d %-5s "%(M,kd)+"  ".join("R=%d S=%.3f C/S=%.4f"%(R,S,C/S) for R,_,S,C in out),flush=True)
