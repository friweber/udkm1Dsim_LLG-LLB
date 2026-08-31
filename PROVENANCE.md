# Vendored udkm1Dsim -- heat + strain only

This branch is the MINIMAL slice of the accelerated toolbox: pristine
upstream udkm1Dsim, plus only the Numba kernels `HeatNumba` and
`PhononNumba` need. If you want the full toolbox -- X-ray diffraction and
LLG/LLB spin dynamics included -- use the `udkm_fast` branch instead.

    upstream   https://github.com/dschick/udkm1Dsim.git
    commit     aa8bba89a0543dd2b686c852decadd7048970310
    date       2026-07-22 08:41:05 +0200
    subject    update badges in README
    version    2.4.0

## What is added on top of pristine upstream

Purely additive -- every upstream file heat and strain touch
(`simulations/heat.py`, `simulations/phonons.py`, `structures/layers.py`,
`structures/structure.py`, ...) is byte-for-byte the commit above, unchanged:

    udkm1Dsim/fast/                  Numba kernels (numpy + numba only;
                                     never imports udkm1Dsim)
        heat.py                      finite-volume heat diffusion, K coupled
                                     subsystems, the theta method (backward
                                     Euler / Crank-Nicolson)
        phonons.py                   linear-chain acoustics, velocity Verlet,
                                     a discrete PML absorbing boundary
        tables.py                    turns the toolbox's lambdified material
                                     properties into interpolation tables,
                                     without recognising their form -- so an
                                     M3TM (or any other multi-bath coupling)
                                     runs as an ordinary K-subsystem problem,
                                     with no special-cased kernel
        bridge.py                   reads a udkm1Dsim Structure into the
                                     plain arrays the kernels take

    udkm1Dsim/simulations/heat_numba.py     HeatNumba: drop-in for Heat
    udkm1Dsim/simulations/phonons_numba.py  PhononNumba: drop-in for PhononNum
    udkm1Dsim/simulations/_progress.py      a progress bar that works in
                                            scripts, notebooks, and off
    udkm1Dsim/__init__.py                   exports HeatNumba, PhononNumba,
                                            fast (three lines added)

## Use

    import udkm1Dsim as ud

    h = ud.Heat(S, True)          ->   h = ud.HeatNumba(S, True)
    p = ud.PhononNum(S, True)     ->   p = ud.PhononNumba(S, True, n_pml=60)

    temp_map, dTm  = h.get_temp_map(delays, init_temp)      # unchanged call
    strain_map     = p.get_strain_map(delays, temp_map, dTm)

Material properties are read straight from the Structure's own lambdified
strings -- no material file needs to change. Face conductivity is the
width-weighted harmonic mean, unconditionally: it reproduces upstream's own
Radau solve to ~0.2% of the temperature excursion, and is the physically
correct flux-continuous value where upstream's own downwind convention is
not (an insulator sitting above a metal, for instance, keeps its own
temperature here rather than being handed the metal's electron heat).

Developed and used in https://github.com/friweber/heat_sim.
