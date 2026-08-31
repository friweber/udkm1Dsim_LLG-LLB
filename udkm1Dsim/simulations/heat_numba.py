"""Numba-accelerated drop-in for :class:`~udkm1Dsim.simulations.heat.Heat`.

Swap one class name and nothing else changes::

    h = ud.Heat(S, True)            ->   h = ud.HeatNumba(S, True)
    h.excitation = {...}                 h.excitation = {...}
    temp_map, dTm = h.get_temp_map(delays, 300)

Everything except the integrator is inherited: caching and hashing, the
``excitation`` setter and its multi-pulse bookkeeping, the boundary
conditions, and -- importantly -- the multilayer absorption profile. The
material files stay the single source of truth for both routes, because this
class re-reads the very same Structure rather than restating anything. The
cache key does include which integrator produced a result, so switching
solvers re-runs rather than serving the other one's answer.

WHAT IS ACTUALLY REPLACED. ``Heat`` builds a right-hand side and hands it to
``solve_ivp`` with Radau. This class instead flattens the Structure into plain
arrays (:mod:`udkm1Dsim.fast.bridge`) and marches a Crank-Nicolson
finite-volume kernel (:mod:`udkm1Dsim.fast.heat`). Only ``calc_temp_map`` and the cache key are
overridden; ``get_temp_map`` above them is untouched.

NO SWITCHES. Face conductivity is a property of the sample, not a setting: the
width-weighted harmonic mean is the correct flux-continuous face value and is
what this class uses, always. udkm1Dsim's own convention -- kappa taken from
the higher-index neighbour -- is wrong when an insulator sits above a metal,
because glass has no electronic conductivity and no electron heat capacity, so
a downwind face pours hot metal electrons into a cell that cannot store them.
It survives in the kernel only so the upstream comparison can be demonstrated,
and is not reachable from here.

Nor is there a magnetic-heat-capacity knob. Koopmans' M3TM has no magnetic
energy in its balance at all, and bolting c_s(m) onto the phonon bath was an
ad-hoc repair charged to the wrong subsystem -- in an itinerant ferromagnet the
exchange energy is electronic. This class runs the published model. For spin
energetics, give the spins a real bath in the material file: a real heat
capacity and a real coupling, which conserves energy by construction.
"""

import numpy as np

from .heat import Heat
from ._progress import progress
from ..fast import bridge

__all__ = ['HeatNumba']


class HeatNumba(Heat):
    """Heat diffusion for K coupled subsystems on a Numba Crank-Nicolson kernel.

    Args:
        S (Structure): sample structure.
        force_recalc (bool): force recalculation of results.

    Keyword Args:
        dt (float or 'auto'): fixed time step [s], or ``'auto'`` (default) to
            resolve the pulse finely and the tail coarsely.
        n_picard (int): Picard iterations per step for the nonlinearity in
            c(T) and kappa(T). Default 2.
        plus every keyword :class:`Heat` accepts (``heat_diffusion``,
        ``save_data``, ``cache_dir``, ``disp_messages``, ``progress_bar``, ...).
    """

    def __init__(self, S, force_recalc, **kwargs):
        self.dt = kwargs.pop('dt', 'auto')
        self.n_picard = kwargs.pop('n_picard', 2)
        super().__init__(S, force_recalc, **kwargs)

    def get_hash(self, delays, init_temp, **kwargs):
        """Include the solver's own parameters in the cache key.

        Two things would otherwise collide. The step size and Picard count
        change the answer but are invisible to the parent's hash; and so does
        the INTEGRATOR itself -- a Heat (Radau) result and a HeatNumba result
        for the same sample and excitation hashed identically, so whichever ran
        first was served to whichever asked second. They agree to ~0.2% of the
        temperature excursion, not exactly, so sharing a cache between them was
        never right.
        """
        return super().get_hash(delays, init_temp, solver='numba-theta',
                                dt=self.dt, n_picard=self.n_picard, **kwargs)

    def __str__(self):
        class_str = 'Numba Crank-Nicolson heat solver\n'
        class_str += super().__str__()
        return class_str

    def calc_temp_map(self, delays, input_init_temp):
        """Calculate the temperature map on the Numba kernel.

        Returns the same triple as :meth:`Heat.calc_temp_map`, so the cache
        wrapper in :meth:`Heat.get_temp_map` needs no knowledge of which
        integrator produced it.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            input_init_temp (float, Quantity, ndarray): initial temperature [K].

        Returns:
            (tuple):
            - *temp_map (ndarray[float])* - spatio-temporal temperature map.
            - *delta_temp_map (ndarray[float])* - temperature change map.
            - *checked_excitations (list[ndarray[float]])* - checked excitations.
        """
        init_temp = self.check_initial_temperature(input_init_temp)

        with progress(len(np.atleast_1d(delays)), '_temp_map_',
                      self.progress_bar) as on_step:
            temp_map = bridge.get_temp_map(
                self, delays, init_temp, dt=self.dt, n_picard=self.n_picard,
                verbose=self.disp_messages, on_step=on_step)

        # The toolbox defines delta_temp_map by prepending the initial
        # temperature, differencing, then dropping the prepended row -- so the
        # first entry is the change from init_temp, not zero, and the rest are
        # step-to-step differences. PhononNum consumes it in exactly that
        # sense, so it has to be built the same way here.
        delta_temp_map = np.empty_like(temp_map)
        delta_temp_map[0] = temp_map[0] - init_temp
        delta_temp_map[1:] = np.diff(temp_map, axis=0)

        checked_excitation, _, _, _ = self.check_excitation(delays)
        return (np.squeeze(temp_map), np.squeeze(delta_temp_map),
                checked_excitation)
