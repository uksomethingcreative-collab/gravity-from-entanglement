# Gravity from entanglement: tests of a "breathing whole" picture

Numerical and analytic tests of whether gravity can grow out of entanglement held in balance: tabletop gravity-mediated
entanglement, a lattice toy of space from mutual information, entanglement equilibrium (Jacobson), the clock part of gravity
(PPN gamma), heavy fields and vacuum shifts, a 1D free-fermion chain, and the 'branch rule': the balance must hold as a law in
every branch of a superposition, which separates it from semiclassical gravity on BMV, Page-Geilker and no-signalling. Results, sources and limits are in [NOTE.md](NOTE.md).

Idea and direction: Josh Butler. Calculations and code: Claude (Anthropic). Everything positive here reproduces known physics in an
explicit toy; the open question (why the balance holds) is stated in the note. The note was revised on 20 December 2026 after an
independent referee check (`referee/`) and an extended-precision rerun (`precision/`): several earlier claims were corrected or withdrawn.

Version 1.0 (20 December 2026).

Python 3, numpy, scipy, sympy, mpmath. Each script runs standalone; outputs in `*_output.txt`.
