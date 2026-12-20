"""Space jitter from the balance. Verlinde-Zurek assume the modular energy's wobble equals its average: for the vacuum of a
region, Var(K) = <K>, with K = -log rho_A, so <K> = S (entropy) and Var(K) = C (the 'capacity of entanglement').
Test C/S exactly on free lattices.
  fermions (1D chain, half filling): per correlation eigenvalue z, S = -z ln z - (1-z) ln(1-z), C = z(1-z) ln^2((1-z)/z)
  bosons (scalar, 2D and 3D, Dirichlet box): per symplectic eigenvalue nu, n = nu - 1/2,
      S = (n+1) ln(n+1) - n ln n, C = n(n+1) ln^2((n+1)/n)."""
import numpy as np, sys
sys.path.insert(0,'..'); from emergent import lap, ground
def SC_f(z):
    z=np.clip(z,1e-15,1-1e-15); S=-np.sum(z*np.log(z)+(1-z)*np.log(1-z)); C=np.sum(z*(1-z)*np.log((1-z)/z)**2); return S,C
def SC_b(nu):
    n=np.clip(nu-0.5,1e-15,None); S=np.sum((n+1)*np.log(n+1)-n*np.log(n)); C=np.sum(n*(n+1)*np.log((n+1)/n)**2); return S,C
if __name__=="__main__":
    print("1D free fermions, N = 1200, interval of l sites in the middle")
    N=1200; H=-(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); e,u=np.linalg.eigh(H); Cm=u[:,e<0]@u[:,e<0].T
    ls=[];Ss=[];Cs=[]
    for l in (8,16,32,64,128,256):
        s=np.arange(N//2-l//2,N//2-l//2+l); S,C=SC_f(np.linalg.eigvalsh(Cm[np.ix_(s,s)])); ls.append(l);Ss.append(S);Cs.append(C)
        print("   l = %4d   S = %.4f   C = %.4f   C/S = %.3f"%(l,S,C,C/S))
    print("   slopes vs ln l:  S %.4f, C %.4f  (2D CFT, c = 1: both 1/3 = 0.3333)  -> ratio of slopes %.3f"%(np.polyfit(np.log(ls[2:]),Ss[2:],1)[0],np.polyfit(np.log(ls[2:]),Cs[2:],1)[0],np.polyfit(np.log(ls[2:]),Cs[2:],1)[0]/np.polyfit(np.log(ls[2:]),Ss[2:],1)[0]))
    for dim,L,radii in ((2,48,(3,5,8,12,16)),(3,20,(2,3,4,5,6))):
        K,idx=lap(L,dim); K+=np.eye(L**dim)*1e-6; X,P=ground(K)
        c=(L-1)/2; grid=np.indices((L,)*dim).reshape(dim,-1).T
        print("%dD massless scalar, Dirichlet box L = %d, ball of radius R at the centre"%(dim,L))
        for R in radii:
            s=np.where(np.sum((grid-c)**2,axis=1)<=R*R)[0]
            nu=np.sqrt(np.abs(np.linalg.eigvals(X[np.ix_(s,s)]@P[np.ix_(s,s)]).real))
            S,Cc=SC_b(nu); print("   R = %2d  sites %5d   S = %8.4f   C = %8.4f   C/S = %.3f"%(R,len(s),S,Cc,Cc/S),flush=True)
