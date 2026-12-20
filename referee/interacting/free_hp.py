"""Referee: free-fermion control of interacting/packet.py free() at large l, in mpmath (no 1e-15 clip).
Open chain, hopping 1/2: modes phi_k(j)=sqrt(2/(N+1)) sin(pi k (j+1)/(N+1)), energy cos(pi k/(N+1)); filled where energy<0."""
import sys, numpy as np, mpmath as mp
sys.path.insert(0,'/home/claude/gravity-from-entanglement/interacting')
from packet import packet_amp, beta_w, free
N=int(sys.argv[1]); mp.mp.dps=int(sys.argv[2]); ls=[int(a) for a in sys.argv[3:]]
L=N+1; pref=mp.sqrt(mp.mpf(2)/L)
for l in ls:
    ks=range(1,N+1); filled=[k for k in ks if mp.cos(mp.pi*k/L)<0]; empty=[k for k in ks if mp.cos(mp.pi*k/L)>=0]
    S=lambda k,j: pref*mp.sin(mp.pi*k*(j+1)/L)
    CA=mp.matrix(l,l)
    Sf=[[S(k,j) for j in range(l)] for k in filled]
    for a in range(l):
        for b in range(a,l):
            CA[a,b]=CA[b,a]=mp.fsum(r[a]*r[b] for r in Sf)
    g=packet_amp(N,l,0.4,1/6); gm=[mp.mpc(x.real,x.imag) for x in g]
    p=[mp.mpc(0)]*N
    for k in empty:
        c=mp.fsum(S(k,j)*gm[j] for j in range(l))
        for j in range(N): p[j]+=S(k,j)*c
    nrm=mp.sqrt(mp.fsum(abs(x)**2 for x in p)); p=[x/nrm for x in p]
    z,Z=mp.eigsy(CA)
    # dK = sum_ab h_ab dC_ba, dC_ab = <c_a^dag c_b> change = conj(p_a) p_b ; h = Z log((1-z)/z) Z^T
    dK=mp.mpf(0); zmin=min(min(z[i],1-z[i]) for i in range(l))
    for n in range(l):
        u=[Z[a,n] for a in range(l)]; amp=mp.fsum(u[a]*p[a] for a in range(l)); dK+=mp.log((1-z[n])/z[n])*abs(amp)**2
    dKd,pr,_=free(N,l)
    print("N=%d l=%d dps=%d  exact(hp) %.5f  local %.5f  ratio %.4f   (double code: exact %.4f ratio %.4f)  min(z,1-z)=%s"%(N,l,mp.mp.dps,float(dK),pr,float(dK)/pr,dKd,dKd/pr,mp.nstr(zmin,3)),flush=True)
