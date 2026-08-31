"""Numba-accelerated kernels for udkm1Dsim.

This subpackage is the arithmetic and nothing else. It holds the solvers that
replace the toolbox's inner loops:

    heat      -- finite-volume heat diffusion for K coupled subsystems, on
                 the theta method (backward Euler / Crank-Nicolson)
    phonons   -- linear-chain acoustics, velocity Verlet, with a discrete PML
    xrays     -- the dynamical-diffraction product down a strained stack
    tables    -- turns the toolbox's lambdified material properties into
                 interpolation tables, without recognising their form
    mean_field-- equilibrium magnetisation: Brillouin (Langevin at large S),
                 the reduced-temperature tables and the coupled two-sublattice
                 solve
    magnetization -- LLG and LLB spin dynamics on one RK4 driver
    bridge    -- reads a udkm1Dsim Structure into the plain arrays the kernels
                 take

`heat_backup` and `bridge_backup` are the pre-rewrite kernel and bridge, kept
frozen as a matched pair so the two solvers can be differenced and so scripts
written against the old API keep running. They are deliberately NOT imported
here: they are an archive, not part of the package's surface.

THE ONE RULE: nothing in here imports udkm1Dsim.

Everything is numpy in, numpy out. That keeps the kernels testable on their own
and free of the toolbox's caching, units and object model -- and it is what
lets `bridge` duck-type a Structure rather than depend on the class. The
toolbox-facing half lives one level up, in `udkm1Dsim.simulations.*_numba`,
where thin subclasses of Heat, PhononNum and XrayDyn call in here and inherit
caching, hashing and the excitation machinery untouched.

The rule is checked at import time below, because it is the kind of thing that
decays silently: one convenient `from ..structures import Structure` and the
kernels are no longer independent of the toolbox.
"""

import sys as _sys

from . import bridge, heat, mean_field, phonons, tables, xrays  # noqa: F401

__all__ = ['heat', 'phonons', 'xrays', 'tables', 'mean_field', 'bridge']


def _assert_pure():
    """Fail loudly if a kernel module has grown a dependency on the toolbox.

    Checks the module globals rather than sys.modules: udkm1Dsim is of course
    already being imported when this runs (it is our own parent), so its
    presence in sys.modules proves nothing. What matters is whether any kernel
    module has BOUND a toolbox object.
    """
    leaked = []
    for name in __all__:
        mod = _sys.modules[f'{__name__}.{name}']
        for attr, value in vars(mod).items():
            if attr.startswith('__'):
                continue
            origin = getattr(value, '__module__', None) or getattr(
                value, '__name__', '')
            if isinstance(origin, str) and origin.split('.')[0] == 'udkm1Dsim':
                # our own submodules are fine; anything else is a leak
                if not origin.startswith(f'{__name__}.'):
                    leaked.append(f'{name}.{attr} -> {origin}')
    if leaked:
        raise ImportError(
            'udkm1Dsim.fast must not depend on udkm1Dsim, but found:\n  '
            + '\n  '.join(leaked))


_assert_pure()
del _assert_pure, _sys
