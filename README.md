# udkm1Dsim — Numba heat + strain only

The minimal slice of the accelerated toolbox: pristine upstream udkm1Dsim
(v2.4.0) plus only the Numba kernels `HeatNumba` and `PhononNumba` need —
Crank-Nicolson heat diffusion for K coupled subsystems and velocity-Verlet
strain propagation with a PML absorbing boundary. No X-ray diffraction, no
spin dynamics. For those, use the `udkm_fast` branch instead.

See `PROVENANCE.md` for the exact upstream commit and everything added on
top of it (about 1000 lines, entirely additive).

Developed and used in https://github.com/friweber/heat_sim.
