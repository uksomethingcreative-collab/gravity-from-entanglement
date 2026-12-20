"""Branch clocks in a timeless whole (Page-Wootters). No external time: the total state satisfies a constraint, imposed per
branch (the branch law). Weak field: a system at rest where the potential is Phi has energy (1+Phi)(m + H_int), measured in the
far-away clock's units.
Parts: reference clock R (far away, Phi = 0), source mass B in branch L or R, a probe clock A next to B (a two-level 'ticker'
with gap w) at fixed position, and B's own internal clock (gap w).
Constraint: H_R + sum_i |i><i| (x) H_i = 0, H_i = sum over the other parts of (1 + Phi_i at that part)(m + H_int).
Physical states are built exactly as the constraint's null space (integer spectra, finite periodic clock R), and conditional states
are read off at clock readings t, as in timeless/."""
import numpy as np, itertools
# integer energies (units of the clock spacing), weak-field numbers chosen to be commensurate
m=400000; w=4000
PhiA={'L':0.0025,'R':0.0075}     # potential at probe clock A due to B in branch L / R (B closer in branch R)
PhiB={'L':0.0050,'R':0.0025}     # potential at B's own location (from the environment) in each branch
def E(Phi,n):
    x=(1+Phi)*(m+n*w); assert abs(x-round(x))<1e-6; return int(round(x))
# system basis: (branch, A tick n_A, B internal n_B); energies relative to the far clock
basis=list(itertools.product('LR',(0,1),(0,1)))
Es={b:E(PhiA[b[0]],b[1])+E(PhiB[b[0]],b[2]) for b in basis}
Emin,Emax=min(Es.values()),max(Es.values())
# clock R: levels with energies -Emax..-Emin; physical states = exact null space of H_R + H_S
dR=Emax-Emin+1; HR=-(Emin+np.arange(dR))
def physical(c):   # exact null space: clock level k with HR[k] = -E_b
    return {(int(Es[b]-Emin),b):a for b,a in c.items()}
def conditional(phys,t):   # clock R time state |t> = sum_k e^{-i HR_k t}|k>
    psi={}
    for (k,b),a in phys.items(): psi[b]=psi.get(b,0)+a*np.exp(1j*HR[k]*t)
    n=np.sqrt(sum(abs(v)**2 for v in psi.values())); return {b:v/n for b,v in psi.items()}
assert all(HR[k]+Es[b]==0 for (k,b) in physical({b:1 for b in basis}))
print("constraint satisfied exactly, branch by branch (physical states = null space)")
def run(ampA,ampB,label):
    c0={(br,a,cb):ampA[a]*ampB[cb]/np.sqrt(2) for br in 'LR' for a in (0,1) for cb in (0,1)}
    phys=physical(c0); out=[]
    for t in (0,0.02,0.05,0.1,0.15,0.2):
        psi=conditional(phys,t)
        v=lambda br: np.array([psi[(br,a,cb)] for a in (0,1) for cb in (0,1)])
        out.append(abs(np.vdot(v('L'),v('R')))*2)
    print("%-44s"%label+" ".join("%.4f"%x for x in out))
h=np.array([1,1])/np.sqrt(2); g=np.array([1,0])
print("visibility of B's superposition at far-clock times t = 0 .02 .05 .1 .15 .2")
run(g,g,"no clocks ticking")
run(h,g,"probe clock A (beside B) ticking")
print("%-44s"%"  prediction |cos(w dPhi_A t/2)|"+" ".join("%.4f"%abs(np.cos(w*(PhiA['R']-PhiA['L'])*t/2)) for t in (0,0.02,0.05,0.1,0.15,0.2)))
run(g,h,"B's own internal clock ticking")
print("%-44s"%"  prediction |cos(w dPhi_B t/2)|"+" ".join("%.4f"%abs(np.cos(w*(PhiB['R']-PhiB['L'])*t/2)) for t in (0,0.02,0.05,0.1,0.15,0.2)))
# tendency comparison: one averaged geometry -> A's clock ticks at the averaged rate in both branches -> no which-branch record
print("tendency (averaged geometry): probe clock A ticks at the same averaged rate in both branches -> visibility stays 1.0000")
print("Relative phase rate between B's branches (no clocks ticking), in far-clock units: %d = m(dPhi_A + dPhi_B) = %.1f"%(Es[('R',0,0)]-Es[('L',0,0)],m*(PhiA['R']-PhiA['L']+PhiB['R']-PhiB['L'])))
