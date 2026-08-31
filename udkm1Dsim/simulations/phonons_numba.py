"""Numba-accelerated drop-in for :class:`~udkm1Dsim.simulations.phonons.PhononNum`.

Swap one class name::

    p = ud.PhononNum(S, True)   ->   p = ud.PhononNumba(S, True)
    strain_map = p.get_strain_map(delays, temp_map, delta_temp_map)

WHY AN EXPLICIT INTEGRATOR HERE, WHEN THE HEAT SOLVER IS IMPLICIT. Diffusion is
stiff -- its fastest mode is set by the grid, which is why the heat solver pays
for implicit steps. A wave equation is not: the fastest mode is the
zone-boundary phonon, and the stability limit is a real physical time (~40 fs
for a 0.2 nm cell at 5 nm/ps), not a discretisation artefact. Refining the grid
refines the physics with it. So the right integrator is an explicit symplectic
one, and the velocity-Verlet predictor-corrector in
:mod:`udkm1Dsim.fast.phonons` costs two force evaluations per step with no
linear solve at all.

THE PERFECTLY MATCHED LAYER. ``n_pml=N`` appends N absorbing cells of whatever
material the sample *ends* in, so a strain pulse leaves the simulated region
instead of echoing off the bottom. That lets the substrate be sized by the heat
problem rather than by the acoustics, which is usually an order of magnitude
shorter.

**A PML absorbs sound, not heat.** Nothing in it carries energy away
thermally, so a substrate shortened for acoustic reasons must still be long
enough for the heat to spread into. Cut below that and the film cannot get rid
of its energy: it stays too hot, its thermal expansion is too large, and the
strain is wrong for a reason that has nothing to do with the echo one set out
to remove. The failure is a cliff, not a slope -- on the Ni/glass demo, two
thermal diffusion lengths of substrate cost 0.07 K while one costs 15.6 K.
Size the substrate at several sqrt(D t) and check the temperature against a
longer run.
"""

import numpy as np

from .phonons import PhononNum
from ._progress import progress
from ..fast import bridge

__all__ = ['PhononNumba']


class PhononNumba(PhononNum):
    """Linear-chain acoustics on a Numba velocity-Verlet kernel.

    Args:
        S (Structure): sample structure.
        force_recalc (bool): force recalculation of results.

    Keyword Args:
        n_pml (int): absorbing cells appended past the sample. 0 (default)
            disables the PML entirely.
        pml_strength (float): sigma in units of the absorber's characteristic
            frequency. 1.0 (default) is Chern's value and needs no spatial
            ramp, because the layer is matched rather than merely lossy.
        safety (float): fraction of the stability limit used as the time step.
            Set by ACCURACY, not stability: measured against a converged
            toolbox solve on Ni/glass, 0.2 gives 1.5 % RMS strain error, 0.05
            gives 0.56 % and 0.02 gives 0.10 %. The default 0.05 is the knee.
        dt (float): fixed time step [s], overriding the safety-factor choice.

        plus every keyword :class:`PhononNum` accepts (``only_heat``,
        ``save_data``, ``cache_dir``, ``disp_messages``, ``progress_bar``, ...).
    """

    def __init__(self, S, force_recalc, **kwargs):
        self.n_pml = kwargs.pop('n_pml', 0)
        self.pml_strength = kwargs.pop('pml_strength', 1.0)
        self.safety = kwargs.pop('safety', 0.05)
        self.dt = kwargs.pop('dt', None)
        super().__init__(S, force_recalc, **kwargs)

    def get_hash(self, delays, temp_map, delta_temp_map, **kwargs):
        """Include the solver's own parameters in the cache key.

        The parent hashes the delays, the temperature maps and the structure,
        which is everything that identifies a result for PhononNum -- but not
        n_pml, the PML strength, the safety factor or a fixed dt, all of which
        change the answer here. Without this, a cached run with no absorber
        would be handed back for a run that asked for sixty cells of one, and
        the only symptom would be an echo that should not be there.
        """
        return super().get_hash(delays, temp_map, delta_temp_map,
                                n_pml=self.n_pml,
                                pml_strength=self.pml_strength,
                                safety=self.safety, dt=self.dt, **kwargs)

    def __str__(self):
        class_str = 'Numba velocity-Verlet phonon solver\n'
        class_str += super().__str__()
        return class_str

    def calc_strain_map(self, delays, temp_map, delta_temp_map):
        """Calculate the strain map on the Numba kernel.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            temp_map (ndarray[float]): spatio-temporal temperature map.
            delta_temp_map (ndarray[float]): spatio-temporal temperature change.

        Returns:
            (tuple):
            - *strain_map (ndarray[float])* - spatio-temporal strain profile.
            - *sticks_sub_systems (ndarray[float])* - EMPTY, see below.
            - *velocities (ndarray[float])* - EMPTY, see below.

        The second and third elements are returned empty rather than computed.
        :meth:`PhononNum.get_strain_map` unpacks and discards both, and nothing
        in the toolbox or this document reads them, so computing them would be
        work no caller wants. They are kept in the signature only so this class
        stays unpackable exactly like its parent -- if you need per-subsystem
        sticks or velocities, use ``PhononNum``.
        """
        with progress(len(np.atleast_1d(delays)), '_strain_map_',
                      self.progress_bar) as on_step:
            strain_map = bridge.get_strain_map(
                self, delays, temp_map, delta_temp_map,
                dt=self.dt, n_pml=self.n_pml,
                pml_strength=self.pml_strength, safety=self.safety,
                verbose=self.disp_messages, on_step=on_step)

        empty = np.array([])
        return strain_map, empty, empty
