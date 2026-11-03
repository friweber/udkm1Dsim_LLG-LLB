#!/usr/bin/env python

# The MIT License (MIT)
# Copyright (c) 2020 Daniel Schick
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
# EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
# MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
# IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
# DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
# OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE
# OR OTHER DEALINGS IN THE SOFTWARE.

__all__ = ['PolarMOKE', 'characteristic_reflection', 'circular_indices']

__docformat__ = 'restructuredtext'

import numpy as np

from ..helpers import convert_polar_to_cartesian
from .simulation import Simulation


def circular_indices(ref_indices, voigt_constants, mag_z):
    r"""circular_indices

    Refractive indices of the two circularly polarized eigenmodes
    :math:`(1, \pm i)/\sqrt{2}` of a medium with the dielectric tensor

    .. math::

        \varepsilon = \begin{pmatrix} \varepsilon_{xx} & \varepsilon_{xy} \\
            -\varepsilon_{xy} & \varepsilon_{xx}\end{pmatrix}, \qquad
        \varepsilon_{xy} = i\,\varepsilon_{xx}\,Q\,m_z

    for light propagating along :math:`z`, i.e. the polar geometry at normal
    incidence:

    .. math::

        N_\pm^2 = \varepsilon_{xx} \pm i\varepsilon_{xy}
            = \varepsilon_{xx}\,(1 \mp Q\,m_z)

    with :math:`\varepsilon_{xx} = N^2`. The in-plane components of the
    magnetization do not contribute at normal incidence.

    Args:
        ref_indices (ndarray[complex]): refractive indices :math:`N = n + ik`.
        voigt_constants (ndarray[complex]): Voigt constants :math:`Q`.
        mag_z (ndarray[float]): magnetization along :math:`z`, broadcastable.

    Returns:
        (tuple):
        - *N_plus (ndarray[complex])* - index of the :math:`(1, +i)` mode.
        - *N_minus (ndarray[complex])* - index of the :math:`(1, -i)` mode.

    """
    eps = np.asarray(ref_indices, dtype=complex)**2
    QM = np.asarray(voigt_constants, dtype=complex)*mag_z
    return _sqrt_absorbing(eps*(1 - QM)), _sqrt_absorbing(eps*(1 + QM))


def characteristic_reflection(ref_indices, thicknesses, wavelength, n_ambient=1.0,
                              n_substrate=None):
    r"""characteristic_reflection

    Complex amplitude reflection coefficient of a stack of layers at normal
    incidence by the characteristic matrices of the layers (Born & Wolf),
    for a time dependence :math:`e^{-i\omega t}` and :math:`N = n + ik`:

    .. math::

        M_j = \begin{pmatrix} \cos\delta_j & -\frac{i}{N_j}\sin\delta_j \\
            -iN_j\sin\delta_j & \cos\delta_j \end{pmatrix}, \qquad
        \delta_j = \frac{2\pi}{\lambda} N_j d_j

    .. math::

        r = \frac{n_0 M_{11} + n_0 N_s M_{12} - M_{21} - N_s M_{22}}
            {n_0 M_{11} + n_0 N_s M_{12} + M_{21} + N_s M_{22}}

    with :math:`M = \prod_j M_j` from the top to the bottom layer, the
    ambient index :math:`n_0` and the index :math:`N_s` of the semi-infinite
    substrate.

    Args:
        ref_indices (ndarray[complex]): refractive indices :math:`K \times L`
            of :math:`L` layers for :math:`K` independent configurations.
        thicknesses (ndarray[float]): thicknesses :math:`K \times L` or
            :math:`L` [m].
        wavelength (float): wavelength [m].
        n_ambient (complex, optional): index of the ambient medium. Defaults
            to 1.
        n_substrate (complex, optional): index of the semi-infinite
            substrate. Defaults to None, the index of the last layer.

    Returns:
        r (ndarray[complex]): reflection coefficients :math:`K`.

    """
    N = np.atleast_2d(np.asarray(ref_indices, dtype=complex))
    K, L = N.shape
    d = np.broadcast_to(np.asarray(thicknesses, dtype=float), (K, L))
    Ns = N[:, -1] if n_substrate is None else np.full(K, n_substrate, dtype=complex)
    M11 = np.ones(K, dtype=complex)
    M12 = np.zeros(K, dtype=complex)
    M21 = np.zeros(K, dtype=complex)
    M22 = np.ones(K, dtype=complex)
    k0 = 2*np.pi/wavelength
    for j in range(L):
        delta = k0*N[:, j]*d[:, j]
        c = np.cos(delta)
        s = np.sin(delta)
        a11, a12, a21, a22 = c, -1j*s/N[:, j], -1j*N[:, j]*s, c
        M11, M12, M21, M22 = (M11*a11 + M12*a21, M11*a12 + M12*a22,
                              M21*a11 + M22*a21, M21*a12 + M22*a22)
    n0 = n_ambient
    num = n0*M11 + n0*Ns*M12 - M21 - Ns*M22
    den = n0*M11 + n0*Ns*M12 + M21 + Ns*M22
    return num/den


class PolarMOKE(Simulation):
    r"""PolarMOKE

    Polar magneto-optical Kerr effect and reflectivity of the sample
    structure at normal incidence, calculated from the depth profiles of the
    magnetization and the strain.

    Instead of weighting the magnetization with an exponential sensitivity
    profile, the reflection of the two circularly polarized eigenmodes is
    calculated for the whole stack with the characteristic matrices of the
    layers, see :func:`characteristic_reflection`: every layer has the
    indices :math:`N_\pm = \sqrt{\varepsilon_{xx}(1 \mp Q\,m_z)}` of its
    ``opt_ref_index`` :math:`N`, its ``voigt_constant`` :math:`Q` and its
    magnetization :math:`m_z(z, t)`, see :func:`circular_indices`
    (:cite:t:`visnovsky2006`). The complex Kerr angle of a linearly polarized
    probe is

    .. math::

        \Phi_K = \theta_K + i\epsilon_K
            = i\,\frac{r_+ - r_-}{r_+ + r_-}

    with the Kerr rotation :math:`\theta_K` and ellipticity
    :math:`\epsilon_K`, which reduces to
    :math:`\Phi_K = -\varepsilon_{xy}/((\varepsilon_{xx}-1)\sqrt{\varepsilon_{xx}})`
    for a semi-infinite medium. Interferences and the phase of the light in
    the probed depth are thereby included, so that rotation and ellipticity
    weight the magnetization profile differently. The strain changes the
    thickness of the layers by :math:`d(1+\eta)` and their index by the
    ``opt_ref_index_per_strain`` :math:`\partial N/\partial\eta`, which
    gives the transient reflectivity.

    The medium below the last layer is semi-infinite with the index of the
    last layer, the ambient medium has the index ``n_ambient``.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.
        wavelength (Quantity, float): wavelength of the probe [m].

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        n_ambient (complex): refractive index of the ambient medium.

    """

    def __init__(self, S, force_recalc, wavelength, **kwargs):
        super().__init__(S, force_recalc, **kwargs)
        try:
            wavelength = wavelength.to('m').magnitude
        except AttributeError:
            pass
        self.wavelength = float(wavelength)
        self.n_ambient = kwargs.get('n_ambient', 1.0)

    def optical_constants(self):
        """optical_constants

        Refractive indices, their change per strain and the Voigt constants of
        all layers.

        Returns:
            (tuple):
            - *N (ndarray[complex])* - refractive indices :math:`L`.
            - *dN (ndarray[complex])* - change per strain :math:`L`.
            - *Q (ndarray[complex])* - Voigt constants :math:`L`.

        """
        handles = self.S.get_layer_vectors()[2]
        N = np.array([complex(layer.opt_ref_index) for layer in handles])
        dN = np.array([complex(layer.opt_ref_index_per_strain) for layer in handles])
        Q = np.array([complex(getattr(layer, 'voigt_constant', 0.0)) for layer in handles])
        if np.any(N == 0):
            raise ValueError('All layers need an opt_ref_index for the magneto-optics!')
        return N, dN, Q

    def calc_signals(self, magnetization_map=None, strain_map=None, mag_z=None):
        r"""calc_signals

        Calculates the reflection coefficients, reflectivity and complex Kerr
        angle for every delay.

        Args:
            magnetization_map (ndarray[float], optional): polar magnetization
                map :math:`M \times L \times 3` ``[amplitude, phi, gamma]``.
            strain_map (ndarray[float], optional): strain map
                :math:`M \times L`.
            mag_z (ndarray[float], optional): magnetization along :math:`z`
                :math:`M \times L`, instead of the ``magnetization_map``.

        Returns:
            signals (dict): ``r_plus``, ``r_minus``, ``r`` (without
            magnetization), the reflectivity ``R`` :math:`|r|^2` of the
            average of both modes, the complex ``kerr`` angle, the
            ``kerr_rotation`` and ``kerr_ellipticity`` [rad], each of length
            :math:`M`.

        """
        L = self.S.get_number_of_layers()
        if mag_z is None:
            if magnetization_map is None:
                raise ValueError('Either a magnetization_map or mag_z must be given!')
            mag_z = convert_polar_to_cartesian(np.asarray(magnetization_map))[..., 2]
        mag_z = np.atleast_2d(np.asarray(mag_z, dtype=float))
        M = mag_z.shape[0]
        if mag_z.shape != (M, L):
            raise ValueError('The magnetization must have the dimension M x L!')
        strain = np.zeros((M, L)) if strain_map is None \
            else np.asarray(strain_map, dtype=float).reshape(M, L)

        N0, dN, Q = self.optical_constants()
        d0 = self.S.get_layer_property_vector('_thickness')
        N = N0[np.newaxis, :] + dN[np.newaxis, :]*strain
        d = d0[np.newaxis, :]*(1 + strain)
        N_plus, N_minus = circular_indices(N, Q[np.newaxis, :], mag_z)

        kwargs = {'n_ambient': self.n_ambient}
        r_plus = characteristic_reflection(N_plus, d, self.wavelength, **kwargs)
        r_minus = characteristic_reflection(N_minus, d, self.wavelength, **kwargs)
        r = characteristic_reflection(N, d, self.wavelength, **kwargs)
        kerr = 1j*(r_plus - r_minus)/(r_plus + r_minus)
        return {'r_plus': r_plus, 'r_minus': r_minus, 'r': r,
                'R': 0.5*(np.abs(r_plus)**2 + np.abs(r_minus)**2),
                'kerr': kerr, 'kerr_rotation': kerr.real, 'kerr_ellipticity': kerr.imag}

    def sensitivity(self, magnetic=None, delta=1e-3):
        r"""sensitivity

        Depth sensitivity of the Kerr rotation and ellipticity to the
        magnetization :math:`m_z` of every layer, the complex derivative
        :math:`\partial\Phi_K/\partial m_{z,j}` per layer for a vanishing
        magnetization, calculated by switching on the layers one by one.

        Args:
            magnetic (ndarray[boolean], optional): mask of the layers to
                evaluate, defaults to all layers with a Voigt constant.
            delta (float, optional): magnetization of the test layer.
                Defaults to 1e-3.

        Returns:
            sensitivity (ndarray[complex]): :math:`\partial\Phi_K/\partial
            m_{z,j}` :math:`L`, zero for the other layers.

        """
        L = self.S.get_number_of_layers()
        _, _, Q = self.optical_constants()
        if magnetic is None:
            magnetic = Q != 0
        idx = np.flatnonzero(magnetic)
        mag_z = np.zeros((len(idx), L))
        mag_z[np.arange(len(idx)), idx] = delta
        result = np.zeros(L, dtype=complex)
        if len(idx):
            result[idx] = self.calc_signals(mag_z=mag_z)['kerr']/delta
        return result


def _sqrt_absorbing(eps):
    """square root of the dielectric function on the branch of an absorbing
    medium, Im(N) >= 0 for the time dependence exp(-i omega t)"""
    N = np.sqrt(np.asarray(eps, dtype=complex))
    return np.where(N.imag < 0, -N, N)
