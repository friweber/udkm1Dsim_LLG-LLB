"""Numba-accelerated drop-in for :class:`~udkm1Dsim.simulations.xrays.XrayDyn`.

Swap one class name::

    x = ud.XrayDyn(S, True)   ->   x = ud.XrayNumba(S, True)
    R = x.inhomogeneous_reflectivity(strain_map, strain_vectors)

WHAT IS REPLACED, AND WHAT DELIBERATELY IS NOT. ``XrayDyn`` builds one 2x2
reflection-transmission matrix per unit cell -- from Cromer-Mann form factors,
the polarization factor and the Debye-Waller factor -- and multiplies them down
the stack. Those per-cell matrices depend on the layer and on its strain but
*not* on the delay, so the parent already precomputes them once for a reduced
grid of strain values. That part is cheap and it is pure physics, so it is
inherited verbatim.

Only ``sequential_inhomogeneous_reflectivity`` is overridden -- the loop that
multiplies the matrices down the stack for every delay. This class therefore
knows no X-ray physics whatsoever: handed the parent's own matrices, it must
return the parent's own answer, and a disagreement can only be a bug in the
product loop, never a quiet difference in a form factor or an absorption
convention. Measured agreement is 9.4e-16 relative.

ON THE SPEED-UP, HONESTLY. The parent's per-timestep routine loops over cells
in Python but is already vectorised over q_z in NumPy, and it is fast: the
Numba loop beats it by only ~1.1x, because the work is memory-bound rather than
compute-bound. The larger factor (~8x) comes from not paying the public
wrapper's hashing, caching and dispatch overhead on every call. The reason to
have this class is that it composes with the other fast solvers without
touching a cache file -- not that the product loop was slow.
"""

import numpy as np

from .xrays import XrayDyn
from ._progress import progress
from ..fast import xrays as _kernel

__all__ = ['XrayNumba']


class XrayNumba(XrayDyn):
    """Dynamical X-ray diffraction with the stack product on a Numba kernel.

    Args:
        S (Structure): sample structure.
        force_recalc (bool): force recalculation of results.

    Keyword Args:
        as accepted by :class:`XrayDyn` (``save_data``, ``cache_dir``,
        ``disp_messages``, ``progress_bar``, ...).
    """

    def __str__(self):
        class_str = 'Numba dynamical X-ray diffraction\n'
        class_str += super().__str__()
        return class_str

    def sequential_inhomogeneous_reflectivity(self, strain_map, strain_vectors,
                                              RTM, temp_map):
        """Reflectivity for every delay, with the stack product in Numba.

        Args:
            strain_map (ndarray[float]): spatio-temporal strain profile.
            strain_vectors (list[ndarray[float]]): reduced strains per unique
                layer.
            RTM (list[ndarray[complex]]): the parent's reflection-transmission
                matrices for all given strains per unique layer.
            temp_map (ndarray[float]): spatio-temporal temperature profile,
                used by the parent for the temperature-dependent Debye-Waller
                factor. It is not read here: by the time this method is
                called the parent has already folded it into ``RTM``, which is
                exactly the division of labour that keeps the physics upstream
                and only the product loop here.

        Returns:
            R (ndarray[float]): inhomogeneous reflectivity, shaped
            ``(n_delays, n_energies, n_qz)`` exactly as the parent returns it.
        """
        uc_indices, _, _ = self.S.get_layer_vectors()
        # get_layer_vectors hands back floats; Numba needs an integer index or
        # it raises a typing error that reads like a bug in the kernel.
        uc_indices = np.asarray(uc_indices, dtype=np.int64)
        strain_map = np.asarray(strain_map, dtype=float)

        n_energies = np.size(self._qz, 0)
        n_delays = np.size(strain_map, 0)
        R = np.zeros([n_delays, n_energies, np.size(self._qz, 1)])

        # The kernel takes one energy at a time -- the matrices for different
        # energies are unrelated, so there is nothing to share between them.
        with progress(n_energies, '_inhomogeneous_reflectivity_',
                      self.progress_bar) as on_step:
            for e in range(n_energies):
                rtm, sv = _kernel.pack_rtm(RTM, strain_vectors,
                                           energy_index=e)
                R[:, e, :] = _kernel.reflectivity(uc_indices, strain_map,
                                                  sv, rtm)
                if on_step is not None:
                    on_step()
        return R
