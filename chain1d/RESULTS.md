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

## Case 2 (case2.py): one particle in a superposition of two distant places vs a 50/50 mixture
- Inside region A (or B) the two states are indistinguishable: max |delta C_A(sup) - delta C_A(mix)| = 1.8e-4 (packet tails). So every
  local balance, and any gravity built from local balances, is identical for the two.
- Between A and B they differ: mutual information rises by 1.342 for the superposition (2 ln 2 = 1.386: genuine entanglement) and by at
  most ln 2 = 0.693 for the mixture (classical 'which side' correlation).

## Literature (agent report, 2026-12-20)
- Jacobson states that entanglement equilibrium is "formulated in the context of semiclassical gravity", with the Einstein tensor
  understood as an expectation value (1505.04753); he also flags coherent states (energy without entanglement change) as "a challenge";
  Varadarajan 1602.00106.
- Page & Geilker (PRL 47, 979, 1981): a Cavendish balance placed according to a quantum-random outcome; the field followed the realised
  configuration, not the average. This rules out semiclassical gravity without collapse (2207.05029; Carlip 0803.3456: the Moon already
  shows it), not semiclassical gravity with collapse (Kent 2010.11811).
- Semiclassical models give no BMV entanglement (Struyve 2510.20991); classical-quantum couplings need diffusion (2203.01982); whether
  classical gravity can entangle is disputed (Aziz & Howl, Nature 2025, and rebuttals 2511.07348, 2511.19242, 2604.19696).
- No paper found giving an operator-valued / branch-by-branch entanglement equilibrium, or explicitly arguing that Jacobson-style gravity
  is a classical channel predicting a null BMV result. Possibly an open gap (search not exhaustive).

## Reading
The balance rule as written (on expectation values) is semiclassical gravity: blind to superposition vs mixture (case 2), so
excluded by Page-Geilker unless matter collapses, and expected to give no BMV entanglement. For gravity-from-balance to survive without
collapse, the balance must hold branch by branch (each branch of a superposition with its own geometry), i.e. as an operator statement.
That is the same requirement as "each bead keeps its own clock" (option 1). No existing formulation of that was found.
