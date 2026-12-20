"""1D free-fermion chain at half filling (hopping 1, open ends): a c = 1 conformal field with no zero-mode problem, Fermi velocity
v_F = 2. Interval [x0-R, x0+R]. One extra particle in a smooth wave packet just above the Fermi sea (carrier k_F + q, width sigma),
projected onto empty single-particle states. Exact delta<K_A> = psi_A^dag h_A psi_A, h_A = log((1-C_A)/C_A), against the local
(Bisognano-Wichmann) prediction (2 pi / v_F) sum beta delta eps, beta = (Reff^2 - x^2)/(2 Reff), Reff = R + 1/2.
Bond energy -(c_i^dag c_{i+1} + h.c.) split half to each site."""
import numpy as np, sys
N=int(sys.argv[1]) if len(sys.argv)>1 else 1200
H=-(np.diag(np.ones(N-1),1)+np.diag(np.ones(N-1),-1)); e,u=np.linalg.eigh(H)
occ=e<0; C=(u[:,occ]@u[:,occ].T)                       # <c_i^dag c_j> (real)
x0=N//2; vF=2.0
def packet(sig,q):
    j=np.arange(N); psi=np.exp(-(j-x0)**2/(4*sig**2))*np.exp(1j*(np.pi/2+q)*(j-x0))
    psi=u[:,~occ]@(u[:,~occ].T@psi); return psi/np.linalg.norm(psi)
def run(R,sig,q,clip=1e-14):
    psi=packet(sig,q); dC=np.outer(psi.conj(),psi).real   # delta <c_i^dag c_j> (real part suffices for real symmetric h)
    dCfull=np.outer(psi.conj(),psi)
    E=np.real(psi.conj()@H@psi)
    s=np.arange(x0-R,x0+R+1); CA=C[np.ix_(s,s)]; z,Z=np.linalg.eigh(CA); z=np.clip(z,clip,1-clip)
    hA=(Z*np.log((1-z)/z))@Z.T
    dK=np.real(psi[s].conj()@hA@psi[s])
    bond=-2*np.real(dCfull[np.arange(N-1),np.arange(1,N)])  # delta of -(c_i^dag c_{i+1} + h.c.)
    de=np.zeros(N); de[:-1]+=bond/2; de[1:]+=bond/2
    Re=R+0.5; beta=(Re**2-(s-x0)**2)/(2*Re); pred=2*np.pi/vF*np.sum(beta*de[s])
    big=np.abs(np.log((1-z)/z))>25; w_big=np.sum(np.abs(Z[:,big].T@psi[s])**2)
    return dK,pred,E,de[s].sum()/de.sum(),w_big
if __name__=="__main__":
  print("N=%d half-filled fermion chain; packet width sigma = R/3, carrier k_F + q"%N)
  for q in (0.1,0.3):
    print(" q=%.1f:   R | exact d<K> | local (2pi/vF) sum beta deps | ratio | energy inside | packet weight on near-pure modes"%q)
    for R in (10,20,40,80,160,240):
        dK,pred,E,inside,wb=run(R,R/3,q)
        print("        %4d | %9.4f | %9.4f | %.4f | %.3f | %.1e"%(R,dK,pred,dK/pred,inside,wb),flush=True)
