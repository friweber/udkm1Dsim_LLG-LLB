# udkm1Dsim — Numba fast path

This branch carries a vendored copy of upstream `udkm1Dsim` (see
`PROVENANCE.md` for the exact commit) with a Numba-accelerated fast path
added on top: Crank-Nicolson heat diffusion, phonon/strain propagation with
a PML boundary, dynamical X-ray diffraction, and LLG/LLB spin dynamics
(including two-sublattice ferrimagnets). See `PROVENANCE.md` for the full
list of what was added and modified relative to upstream.

Developed and used in https://github.com/friweber/heat_sim.
