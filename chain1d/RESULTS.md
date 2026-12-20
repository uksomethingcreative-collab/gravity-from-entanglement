# Point 1: same energy, different entanglement — 1D chains (chain.py, fermions.py, case1.py)

## Is the toy the problem? Locality of the modular Hamiltonian on a 1D chain
- Massless boson chain (chain.py): a field-smeared particle is not local in 1D (IR-dominated; ratio ~2 at all R). A momentum-smeared
  particle gives 1.07 -> 1.53 as R grows from 5 to 120: the 1D massless boson's zero-mode problem spoils the local form.
- Free fermions at half filling (fermions.py, N = 1200, v_F = 2), a genuine c = 1 conformal field with no zero mode. Smooth particle
  just above the Fermi sea, width R/3. Exact delta<K_A> / local (2 pi / v_F) sum beta delta eps:
  | R | q = 0.1 | q = 0.3 |
  |---|---|---|
  | 10 | 1.006 | 1.011 |
  | 20 | 1.003 | 1.006 |
  | 40 | 1.004 | (precision limit) |
  | 80 | 1.005 | (precision limit) |
  Where the packet sits mostly on modes within 1e-14 of purity (last column of fermions_output.txt ~1), double precision saturates
  (delta<K> -> ~32) and the ratio collapses: a precision limit, flagged, not physics.
- So the 8-30% gap in the 3D boson toy came from small regions and the boson's quirks, not from the idea: in a proper conformal chain
  the local balance holds to 0.3-1%.

## Case 1 (case1.py): a particle vs a classical-style density wave with the same energy
| R | state | energy | delta S_A | delta<K_A> exact | local | ratio |
|---|---|---|---|---|---|---|
| 20 | particle | 0.2261 | = delta<K> (first law, small admixture) | 6.382 | 6.363 | 1.003 |
| 20 | density wave (local phase twist) | 0.2261 | 0 exactly | 6.136 | 6.118 | 1.003 |
| 40 | particle | 0.2004 | = delta<K> | 11.406 | 11.357 | 1.004 |
| 40 | density wave | 0.2004 | 0 exactly | 10.702 | 10.673 | 1.003 |
Both obey the local energy balance to 0.3%; gravity sourced by energy (Jacobson/Einstein) treats them alike (the few-% difference in
delta<K> is their different energy profiles), while gravity sourced by entanglement would not feel the density wave at all.
Gravitating classical bodies (and wave-like dark-matter halos, if dark matter is axion-like) therefore favour energy as the source.
