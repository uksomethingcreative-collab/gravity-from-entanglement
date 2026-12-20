"""Law (balance holds in every branch: geometry is correlated with each matter branch) vs tendency (balance holds on averages:
one geometry sourced by <T>, i.e. semiclassical / Newton-Schrodinger), on three tests.
 T1 BMV: entangling phase (from branch_bmv.py; reproduced here analytically).
 T2 Page-Geilker: a mass is put left or right by a quantum coin; what field does a probe measure?
 T3 signalling: Alice and Bob share (|0>|L> + |1>|R>)/sqrt2; Bob's mass B pulls on Bob's probe C. Alice, far away, chooses to
    measure her qubit in Z or X. Can Bob tell which from his probe? (Tendency version needs collapse to pass T2; collapse +
    mean-field gravity is the Gisin-type non-linear case.)
Probe C: Gaussian packet, width s, kicked by impulse J (force x time) from B; Bob measures C's momentum. Units: J in units of the
packet's momentum spread."""
import numpy as np
p=np.linspace(-12,12,24001); dp=p[1]-p[0]
g=lambda m: np.exp(-(p-m)**2/2)/np.sqrt(2*np.pi)
JL,JR=+2.0,-1.0          # kicks on C when B is left / right (different distances)
print("T1 BMV entangling phase: law = Newton per branch (branch_bmv.py: ratio 1.02); tendency = 0 exactly")
print("T2 Page-Geilker (coin puts B left or right, decoheres): field on probe")
print("   law: follows the realised position (kick %.1f or %.1f)"%(JL,JR))
print("   tendency, no collapse: average kick %.2f every run -> contradicts the 1981 result (field followed the realised position)"%((JL+JR)/2))
print("   tendency + collapse: follows the realised position -> passes")
# T3
law_Z = 0.5*g(JL)+0.5*g(JR)          # Alice Z: Bob's B is L or R
law_X = 0.5*g(JL)+0.5*g(JR)          # Alice X: B in (L+-R)/sqrt2, but geometry correlated with branch -> C sees L or R branch
ten_Z = 0.5*g(JL)+0.5*g(JR)          # collapse to L or R, mean field = that position
ten_X = g((JL+JR)/2)                 # collapse to (L+-R)/sqrt2: mean field = average position, for both outcomes
tv=lambda a,b: 0.5*np.sum(np.abs(a-b))*dp
print("T3 signalling: Bob's probe distribution, Alice measures Z vs X")
print("   law:                 difference (total variation) %.1e -> no signal"%tv(law_Z,law_X))
d=tv(ten_Z,ten_X)
print("   tendency + collapse: difference %.3f -> Bob guesses Alice's choice right %.1f%% per run; ~%d runs for 99%% confidence"%(d,100*(0.5+d/2),int(np.ceil(np.log(100)/(-np.log(1-d**2)))) ))
