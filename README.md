# Lattice tests of entanglement equilibrium and the QNEC

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25572107.svg)](https://doi.org/10.5281/zenodo.25572107)

The questions explored here started from ideas in Josh Butler's book *The Breathing Whole* (gravity as clocks disagreeing; space and gravity from entanglement held in balance). The repository tests those ideas against standard physics; it does not assume them.

Numerical and analytic tests of whether gravity can grow out of entanglement held in balance: tabletop gravity-mediated
entanglement, a lattice toy of space from mutual information, entanglement equilibrium (Jacobson), the clock part of gravity
(PPN gamma), heavy fields and vacuum shifts, a 1D free-fermion chain, and the 'branch rule': the balance must hold as a law in
every branch of a superposition, which separates it from semiclassical gravity on BMV, Page-Geilker and no-signalling. Results, sources and limits are in [NOTE.md](NOTE.md).

Idea and direction: Josh Butler. Calculations and code: Claude (Anthropic). Everything positive here reproduces known physics in an
explicit toy; the open question (why the balance holds) is stated in the note. The note was revised on 20 December 2026 after an
independent referee check (`referee/`) and an extended-precision rerun (`precision/`): several earlier claims were corrected or withdrawn.

Version 1.1 (23 December 2026): adds the lattice QNEC study, written up in [qnec/Lattice_tests_of_the_2D_QNEC_with_kick_states.pdf](qnec/Lattice_tests_of_the_2D_QNEC_with_kick_states.pdf) (status and summary in NOTE.md). Version 1.0 (20 December 2026) covered entanglement equilibrium.

Python 3; see requirements.txt (numpy, scipy, sympy, mpmath; TeNPy for the interacting runs). Each script runs standalone; outputs in `*_output.txt`.
