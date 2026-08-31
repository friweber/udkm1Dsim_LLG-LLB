"""Numba-accelerated heat diffusion and strain propagation for udkm1Dsim.

This is the MINIMAL slice of the fast/ subpackage: only what HeatNumba and
PhononNumba need to run.

    heat      -- finite-volume heat diffusion for K coupled subsystems, on
                 the theta method (backward Euler / Crank-Nicolson)
    phonons   -- linear-chain acoustics, velocity Verlet, with a discrete PML
    tables    -- turns the toolbox's lambdified material properties into
                 interpolation tables, without recognising their form
    bridge    -- reads a udkm1Dsim Structure into the plain arrays the kernels
                 take

The full toolbox (this repo's `udkm_fast` branch) also carries an X-ray
diffraction kernel and LLG/LLB spin dynamics; neither is needed for heat or
strain and both are left out here on purpose, along with the frozen
pre-rewrite archive (`heat_backup.py` / `bridge_backup.py`) that the full
branch keeps for comparison.

THE ONE RULE: nothing in here imports udkm1Dsim. Everything is numpy in,
numpy out, which keeps the kernels testable on their own and lets `bridge`
duck-type a Structure rather than depend on the class. The toolbox-facing
half lives one level up, in `udkm1Dsim.simulations.{heat,phonons}_numba`,
where thin subclasses of Heat and PhononNum call in here and inherit caching,
hashing and the excitation machinery untouched.
"""

import sys as _sys

from . import bridge, heat, phonons, tables  # noqa: F401

__all__ = ['heat', 'phonons', 'tables', 'bridge']


def _assert_pure():
    """Fail loudly if a kernel module has grown a dependency on the toolbox."""
    leaked = []
    for name in __all__:
        mod = _sys.modules[f'{__name__}.{name}']
        for attr, value in vars(mod).items():
            if attr.startswith('__'):
                continue
            origin = getattr(value, '__module__', None) or getattr(
                value, '__name__', '')
            if isinstance(origin, str) and origin.split('.')[0] == 'udkm1Dsim':
                if not origin.startswith(f'{__name__}.'):
                    leaked.append(f'{name}.{attr} -> {origin}')
    if leaked:
        raise ImportError(
            'udkm1Dsim.fast must not depend on udkm1Dsim, but found:\n  '
            + '\n  '.join(leaked))


_assert_pure()
del _assert_pure, _sys
