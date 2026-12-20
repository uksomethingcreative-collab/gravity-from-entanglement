"""Referee check 5: Srednicki radial lattice. Convergence in l_max (tail fitted as power law) and in N; area-ratio fit forms."""
import numpy as np
def mode(l,N):
    j=np.arange(1,N+1,dtype=float); d=((j+.5)**2+(j-.5)**2)/j**2+l*(l+1)/j**2; d[0]=2.25+l*(l+1)
    o=-(j[:-1]+.5)**2/(j[:-1]*(j[:-1]+1)); K=np.diag(d)+np.diag(o,1)+np.diag(o,-1); w,v=np.linalg.eigh(K); s=np.sqrt(w)
    return (v/s)@v.T/2,(v*s)@v.T/2
def SC(XA,PA):
    w,v=np.linalg.eigh(XA); Xh=(v*np.sqrt(w))@v.T; nu=np.sqrt(np.clip(np.linalg.eigvalsh(Xh@PA@Xh),0,None)); n=nu-.5; n=n[n>1e-14]
    return np.sum((n+1)*np.log(n+1)-n*np.log(n)), np.sum(n*(n+1)*np.log((n+1)/n)**2)
def run(N,ns,lmax):
    S={n:np.zeros(lmax+1) for n in ns}; C={n:np.zeros(lmax+1) for n in ns}
    for l in range(lmax+1):
        X,P=mode(l,N)
        for n in ns: s,c=SC(X[:n,:n],P[:n,:n]); S[n][l]=(2*l+1)*s; C[n][l]=(2*l+1)*c
    return S,C
def total(arr,lcut):
    # partial sum to lcut plus power-law tail fitted on [lcut/2, lcut]
    l=np.arange(len(arr)); m=(l>=lcut//2)&(l<=lcut)&(arr>0); p=np.polyfit(np.log(l[m]),np.log(arr[m]),1); a=-p[0]
    tail=np.exp(p[1])*lcut**(1-a)/(a-1); return arr[:lcut+1].sum(), arr[:lcut+1].sum()+tail, a
ns=(10,15,20,25,30,40)
for N,lmax in ((120,4000),(240,4000)):
    S,C=run(N,ns,lmax); TS={};TC={}
    for n in ns:
        s2,sT,aS=total(S[n],2000); c2,cT,aC=total(C[n],2000); s4,sT4,_=total(S[n],4000); c4,cT4,_=total(C[n],4000)
        TS[n]=sT4; TC[n]=cT4
        print("N=%d n=%d: lmax2000 C/S %.4f | lmax4000 C/S %.4f | +tail C/S %.4f (tail exps S %.2f C %.2f; tail share C %.3f%%)"%(N,n,c2/s2,c4/s4,cT4/sT4,aS,aC,100*(cT4-c4)/cT4),flush=True)
    nn=np.array(ns[:5],float)
    for name,cols in (('quad',[nn**2,nn,np.ones_like(nn)]),('quad+ln',[nn**2,nn,np.ones_like(nn),np.log(nn)]),('a n^2+c+ln',[nn**2,np.ones_like(nn),np.log(nn)])):
        A=np.vstack(cols).T; a=np.linalg.lstsq(A,[TS[x] for x in ns[:5]],rcond=None)[0][0]; b=np.linalg.lstsq(A,[TC[x] for x in ns[:5]],rcond=None)[0][0]
        print("   N=%d fit %-10s (n=10..30, tail-corrected): S %.4f n^2, C %.4f n^2, ratio %.3f"%(N,name,a,b,b/a))
