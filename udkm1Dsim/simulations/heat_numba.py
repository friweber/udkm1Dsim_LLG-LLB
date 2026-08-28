"""Numba-accelerated drop-in for :class:`~udkm1Dsim.simulations.heat.Heat`.

Swap one class name and nothing else changes::

    h = ud.Heat(S, True)            ->   h = ud.HeatNumba(S, True)
    h.excitation = {...}                 h.excitation = {...}
    temp_map, dTm = h.get_temp_map(delays, 300)

Everything except the integrator is inherited: caching and hashing, the
``excitation`` setter and its multi-pulse bookkeeping, the boundary
conditions, and -- importantly -- the multilayer absorption profile. The
material files stay the single source of truth for both routes, because this
class re-reads the very same Structure rather than restating anything.

WHAT IS ACTUALLY REPLACED. ``Heat`` builds a right-hand side and hands it to
``solve_ivp`` with Radau. This class instead flattens the Structure into plain
arrays (:mod:`udkm1Dsim.fast.bridge`) and marches a Crank-Nicolson
finite-volume kernel (:mod:`udkm1Dsim.fast.heat`). Only ``calc_temp_map`` is
overridden; ``get_temp_map`` above it is untouched, so a cached result from
either route loads identically.

FACE CONDUCTIVITY IS A PROPERTY OF THE SAMPLE, NOT A SETTING. The default
``face_mode=HARMONIC`` takes the width-weighted harmonic mean of the two
neighbouring conductivities, which is the correct flux-continuous face value.
``DOWNWIND`` reproduces udkm1Dsim's own convention -- kappa taken from the
higher-index neighbour -- and exists to compare the two. That convention is
wrong when an insulator sits *above* a metal: glass has no electronic
conductivity and no electron heat capacity, so a downwind face pours hot metal
electrons into a cell that cannot store them.
"""

import numpy as np

from .heat import Heat
from ._progress import progress
from ..fast import bridge
from ..fast import heat as _kernel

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
        face_mode (int): ``HARMONIC`` (default) or ``DOWNWIND``; see the module
            docstring.
        cs_scale (float): weight of the magnetic heat capacity c_s(m) added to
            the phonon bath in an M3TM sample. 0 (default) reproduces the
            material file exactly; 1 repairs the capacity the M3TM omits.
        m_tab, cs_m_tab (ndarray): uniform m grid and c_s(m) sampled on it,
            required only when ``cs_scale > 0``.

        plus every keyword :class:`Heat` accepts (``heat_diffusion``,
        ``save_data``, ``cache_dir``, ``disp_messages``, ``progress_bar``, ...).
    """

    # re-exported so callers need not reach into udkm1Dsim.fast
    HARMONIC = _kernel.HARMONIC
    DOWNWIND = _kernel.DOWNWIND

    def __init__(self, S, force_recalc, **kwargs):
        self.dt = kwargs.pop('dt', 'auto')
        self.n_picard = kwargs.pop('n_picard', 2)
        self.face_mode = kwargs.pop('face_mode', _kernel.HARMONIC)
        self.cs_scale = kwargs.pop('cs_scale', 0.0)
        self.m_tab = kwargs.pop('m_tab', None)
        self.cs_m_tab = kwargs.pop('cs_m_tab', None)
        super().__init__(S, force_recalc, **kwargs)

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
                self, delays, init_temp,
                dt=self.dt, n_picard=self.n_picard, face_mode=self.face_mode,
                m_tab=self.m_tab, cs_m_tab=self.cs_m_tab,
                cs_scale=self.cs_scale, verbose=self.disp_messages,
                on_step=on_step)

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
