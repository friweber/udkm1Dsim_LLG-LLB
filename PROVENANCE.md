# Vendored udkm1Dsim

This directory is a vendored copy of the upstream toolbox, kept inside this
repository so that one clone gives you the toolbox, the accelerated solvers,
the section scripts and the document together.

    upstream   https://github.com/dschick/udkm1Dsim.git
    commit     aa8bba89a0543dd2b686c852decadd7048970310
    date       2026-07-22 08:41:05 +0200
    subject    update badges in README
    version    2.4.0

The embedded `.git` was removed on vendoring: it held no local commits or
branches beyond upstream, so nothing is lost that a fresh clone would not
restore, and it was 99 MB of history this repository has no use for.

## What has been added on top of upstream

Mostly additive:

    udkm1Dsim/fast/                  Numba kernels (numpy + numba only;
                                     never imports udkm1Dsim)
    udkm1Dsim/simulations/*_numba.py thin subclasses of Heat, PhononNum,
                                     XrayDyn, and the LLG/LLB magnetization
                                     solvers, that call those kernels
    udkm1Dsim/simulations/_progress.py  a progress bar that works in scripts,
                                     in notebooks, and when switched off

### Upstream files that ARE modified

`udkm1Dsim/__init__.py`
:   gains the new exports (`HeatNumba`, `PhononNumba`, `XrayNumba`,
    `LLGNumba`, `LLBNumba`, `fast`).

`udkm1Dsim/structures/layers.py`
:   `Layer.__init__` gains optional magnetic keywords, every one of them
    inert at its default so an existing structure behaves exactly as before:
    `alpha`, `R` (LLG + M3TM); `aniso_type` / `aniso_k1` / `aniso_k2`
    (hexagonal and cubic anisotropy, alongside the untouched per-axis term);
    `mag_elastic_coupling` / `mag_elastic_q` (magnetoelastic coupling to
    eta_zz); `gyro_ratio`; and `sublattices` / `exch_coupling_inter` for
    two-sublattice ferrimagnets and antiferromagnets.

`udkm1Dsim/simulations/magnetization.py`
:   ONE validation relaxed in `Magnetization.get_magnetization_map`:
    `init_mag` was required to have shape exactly `(3,)`, which the numba
    solvers' per-layer / per-sublattice initial states cannot satisfy. It now
    requires only that the last axis be the 3 vector components; each solver
    does its own, more specific, check against the structure it was built for
    (the base class cannot, since it does not know the sublattice count).
    Upstream `LLB` only ever passes `(3,)`, so its behaviour is unchanged.

To re-sync with upstream, clone it fresh and re-apply the additions above,
then re-apply the three modifications listed here.
