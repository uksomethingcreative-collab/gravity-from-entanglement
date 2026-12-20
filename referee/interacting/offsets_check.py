"""Referee: sensitivity of the free-fermion control ratio to the lattice offsets in beta(x) (wall position, Leff, entangling point)."""
import sys, numpy as np
sys.path.insert(0,'/home/claude/gravity-from-entanglement/interacting')
import packet
def beta(N,l,x0,Lp,lp):
    x=np.arange(N)+x0; L=N+Lp; lA=l+lp
    return (L/np.pi)*(np.cos(np.pi*x/L)-np.cos(np.pi*lA/L))/np.sin(np.pi*lA/L)
for N,l in ((16,6),(16,8),(400,10),(400,20)):
    base=None
    for x0,Lp,lp in ((1,1,0.5),(1,1,0.0),(1,1,1.0),(0.5,0,0.5),(1,0,0.5)):
        packet.beta_w=lambda N_,l_,a=x0,b=Lp,c=lp: beta(N_,l_,a,b,c)
        dK,pr,_=packet.free(N,l); print("N=%3d l=%2d  x=j+%.1f Leff=N+%d lA=l+%.1f  ratio %.4f"%(N,l,x0,Lp,lp,dK/pr))
