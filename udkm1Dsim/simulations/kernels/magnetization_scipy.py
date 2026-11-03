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

r"""Scipy-based kernel for the magnetization dynamics.

This is the reference implementation of the Landau-Lifshitz-Gilbert (LLG),
inertial LLG (iLLG) and Landau-Lifshitz-Bloch (LLB) equations and the default
backend of the magnetization simulations. Every right-hand side -
:func:`llg_rhs`, :func:`illg_rhs` and :func:`llb_rhs` - is assembled from
small functions, one per physical term, which are vectorized with ``numpy``
over all magnetic layers and their sublattices. The time integration is done
by ``scipy.integrate.solve_ivp`` or by the fixed-step :func:`integrate_rk4`.

Every magnetic layer carries :math:`P \geq 1` magnetic sublattices, which
are coupled by the mean-field exchange matrix :math:`J_{ab}` of the layer.
:math:`P = 1` is a ferromagnet, :math:`P = 2` with a negative off-diagonal
coupling a ferrimagnet or, for identical sublattices, an antiferromagnet.

All models share the same static effective field, see
:func:`effective_field`: the external field, the easy-axis anisotropy field,
the exchange field between the same sublattice of neighbouring layers and the
magnetoelastic field from the strain of the layers. The LLG and iLLG add the
full mean-field exchange field of the other sublattices, the LLB its
transverse part and the longitudinal field. All fields are in tesla. The
time-dependent inputs - the external field, the magnetization norm, the
temperature and the strain - are given on the delay grid as :class:`Inputs`
and are interpolated linearly in time, the material parameters are passed as
:class:`MagneticParameters`, which also carries the temperature tables of the
equilibrium quantities of the LLB, see
:func:`~udkm1Dsim.simulations.kernels.mean_field.equilibrium_tables`.

The state of the models differs:

* **LLG**: the unit vector :math:`\mathbf{n}` of each sublattice. The norm
  :math:`m(t)` of the magnetization is an input and rescales the fields.
* **iLLG**: the unit vector :math:`\mathbf{n}` and its velocity
  :math:`\mathbf{v} = \dot{\mathbf{n}}` of each sublattice. The second-order
  equation of the inertial dynamics is split into two first-order ones.
* **LLB**: the full vector :math:`\mathbf{m}` of each sublattice, whose norm is
  a dynamic variable.

"""

__all__ = ['GAMMA_E', 'MIN_MAG', 'MODELS', 'Inputs', 'MagneticParameters', 'prepare_inputs',
           'time_weights', 'interpolate_inputs', 'external_field', 'anisotropy_field',
           'interlayer_exchange_field', 'magnetoelastic_field', 'magnetoelastic_stress',
           'effective_field',
           'sublattice_exchange_field', 'transverse_sublattice_exchange_field',
           'longitudinal_field', 'exchange_relaxation_torque', 'llg_rhs', 'illg_rhs',
           'llb_rhs', 'RHS', 'integrate_rk4', 'solve']

__docformat__ = 'restructuredtext'

from collections import namedtuple

import numpy as np
from scipy.integrate import solve_ivp
from tqdm.auto import tqdm

from .mean_field import TABLE, interpolate_tables

# gyromagnetic ratio of an electron [rad s^-1 T^-1], including its sign
GAMMA_E = -1.761e11

# floor for magnetization norms that appear in denominators
MIN_MAG = 1e-12

# models and their integer ids as they are handed to the numba kernel
MODELS = {'llg': 0, 'illg': 1, 'llb': 2}

Inputs = namedtuple('Inputs', ['delays', 'H_ext', 'norm_map', 'temp_map', 'strain_map'])
Inputs.__doc__ = r"""Time-dependent inputs of the kernels on the delay grid.

Attributes:
    delays (ndarray[float]): delays :math:`M` [s].
    H_ext (ndarray[float]): external magnetic field :math:`M \times 3` [T].
    norm_map (ndarray[float]): magnetization norm :math:`M \times N \times P`
        of the LLG and iLLG, ones for the LLB.
    temp_map (ndarray[float]): temperature :math:`M \times N` [K] of the
        LLB, zeros for the LLG and iLLG.
    strain_map (ndarray[float]): strain :math:`M \times N`.

"""

MagneticParameters = namedtuple('MagneticParameters', [
    'curie_temps', 'eff_spins', 'lambdas', 'mf_exch_couplings', 'mag_moments',
    'aniso_exponents', 'anisotropies', 'mag_saturations', 'exch_stiffnesses', 'thicknesses',
    'gilbert_dampings', 'inertial_times', 'magnetoelastic_couplings', 'exch_relax_rates',
    'concentrations', 'temp_grid', 'tables', 'active'])
MagneticParameters.__doc__ = r"""Material parameters of the :math:`N` magnetic layers and their
:math:`P` sublattices as the kernels need them, see
:meth:`~udkm1Dsim.simulations.magnetization.Magnetization.get_magnetic_parameters`.

Attributes:
    curie_temps (ndarray[float]): ordering temperatures :math:`N` [K].
    eff_spins (ndarray[float]): effective spins :math:`N \times P`.
    lambdas (ndarray[float]): coupling-to-bath parameters :math:`N \times P`.
    mf_exch_couplings (ndarray[float]): mean-field exchange matrices
        :math:`N \times P \times P` [J].
    mag_moments (ndarray[float]): atomic magnetic moments :math:`N \times P`
        [A m²].
    aniso_exponents (ndarray[float]): exponents of the uniaxial anisotropy
        :math:`N \times P`.
    anisotropies (ndarray[float]): anisotropy vectors
        :math:`N \times P \times 3` [J/m³].
    mag_saturations (ndarray[float]): saturation magnetizations
        :math:`N \times P` [J/T/m³].
    exch_stiffnesses (ndarray[float]): exchange stiffness towards the upper
        and lower layer :math:`N \times 2` [J/m].
    thicknesses (ndarray[float]): thicknesses :math:`N` [m].
    gilbert_dampings (ndarray[float]): Gilbert damping :math:`N \times P`.
    inertial_times (ndarray[float]): inertial relaxation times
        :math:`N \times P` [s].
    magnetoelastic_couplings (ndarray[float]): magnetoelastic coupling
        vectors :math:`(b_x, b_y, b_z)` :math:`N \times P \times 3` [J/m³].
    exch_relax_rates (ndarray[float]): exchange-relaxation rates
        :math:`\lambda_\mathrm{ex}` :math:`N`, zero without exchange
        relaxation.
    concentrations (ndarray[float]): sublattice concentrations
        :math:`N \times P`.
    temp_grid (ndarray[float]): temperature grid of the tables :math:`N_T`
        [K].
    tables (ndarray[float]): equilibrium tables :math:`N \times P \times 4
        \times N_T`, see :data:`~udkm1Dsim.simulations.kernels.mean_field.TABLE`.
    active (ndarray[float]): 1 for existing sublattices, 0 for padding
        :math:`N \times P`.

"""


def prepare_inputs(delays, N, P, H_ext, norm_map=None, temp_map=None, strain_map=None):
    r"""prepare_inputs

    Brings all time-dependent inputs onto their canonical shapes on the
    delay grid, filling in defaults for missing ones. Per-layer norm maps
    :math:`M \times N` are broadcast to all sublattices.

    Args:
        delays (ndarray[float]): delays range of simulation [s].
        N (int): number of magnetic layers.
        P (int): number of sublattices.
        H_ext (ndarray[float]): external magnetic field [T], a single vector
            or one vector per delay :math:`M \times 3`.
        norm_map (ndarray[float], optional): magnetization norm map or None.
        temp_map (ndarray[float], optional): temperature map or None.
        strain_map (ndarray[float], optional): strain map or None.

    Returns:
        inputs (Inputs): inputs.

    """
    delays = np.ascontiguousarray(np.asarray(delays, dtype=float))
    M = len(delays)
    H_ext = np.asarray(H_ext, dtype=float)
    if H_ext.shape == (3,):
        H_ext = np.tile(H_ext, (M, 1))
    elif H_ext.shape != (M, 3):
        raise ValueError('H_ext must have the shape (3,) or (M, 3)!')

    def as_map(values, default):
        if values is None:
            return np.full((M, N), default, dtype=float)
        return np.ascontiguousarray(np.asarray(values, dtype=float).reshape(M, N))

    def as_sublattice_map(values, default):
        if values is None:
            return np.full((M, N, P), default, dtype=float)
        values = np.asarray(values, dtype=float)
        if values.shape == (M, N) or values.shape == (M, N, 1):
            values = np.broadcast_to(values.reshape(M, N, 1), (M, N, P))
        return np.ascontiguousarray(values.reshape(M, N, P))

    return Inputs(delays, np.ascontiguousarray(H_ext), as_sublattice_map(norm_map, 1.0),
                  as_map(temp_map, 0.0), as_map(strain_map, 0.0))


def time_weights(t, delays):
    """time_weights

    Index and weight for the linear interpolation of the inputs at time ``t``
    on the delay grid. Outside of the grid the boundary values are held.

    Args:
        t (float): time.
        delays (ndarray[float]): delays range of simulation [s].

    Returns:
        (tuple):
        - *idx (int)* - index of the lower grid point.
        - *w (float)* - weight of the upper grid point.

    """
    M = len(delays)
    if M < 2:
        return 0, 0.0
    idx = int(np.searchsorted(delays, t, side='right')) - 1
    idx = min(max(idx, 0), M-2)
    w = (t - delays[idx])/(delays[idx+1] - delays[idx])
    return idx, min(max(w, 0.0), 1.0)


def interpolate_inputs(t, inputs):
    """interpolate_inputs

    Linear interpolation of all time-dependent inputs at time ``t``.

    Args:
        t (float): time.
        inputs (Inputs): inputs on the delay grid.

    Returns:
        (tuple):
        - *H_ext (ndarray[float])* - external field [T].
        - *norms (ndarray[float])* - magnetization norms :math:`N \\times P`.
        - *temps (ndarray[float])* - temperatures :math:`N` [K].
        - *strains (ndarray[float])* - strains :math:`N`.

    """
    idx, w = time_weights(t, inputs.delays)

    def interpolate(values):
        if w > 0:
            return (1-w)*values[idx] + w*values[idx+1]
        return values[idx]

    return (interpolate(inputs.H_ext), interpolate(inputs.norm_map),
            interpolate(inputs.temp_map), interpolate(inputs.strain_map))


# effective field, term by term


def external_field(H_ext, N, P):
    """external_field

    The external magnetic field, the same for all layers and sublattices.

    Args:
        H_ext (ndarray[float]): external field [T].
        N (int): number of magnetic layers.
        P (int): number of sublattices.

    Returns:
        B (ndarray[float]): field :math:`N \\times P \\times 3` [T].

    """
    return np.tile(np.asarray(H_ext, dtype=float), (N, P, 1))


def anisotropy_field(m, ref_mags, params):
    r"""anisotropy_field

    Anisotropy field of easy axes along the coordinate axes,
    :cite:t:`raposo2022` Eq. (eS12),

    .. math::

        \mathbf{B}_\mathrm{A} = \frac{2}{M_s}\, m_\mathrm{ref}^{\kappa-2}
            \begin{bmatrix}K_x m_x\\K_y m_y\\K_z m_z\end{bmatrix}

    with the anisotropy constants :math:`K = (K_x, K_y, K_z)` and the exponent
    :math:`\kappa` of their temperature dependence, which is expressed through
    the reference magnetization :math:`m_\mathrm{ref}` - the equilibrium
    magnetization for the LLB, the given norm for the LLG. The field has a
    component along :math:`\mathbf{m}`, which the LLG does not see but which
    enters the longitudinal dynamics of the LLB.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        ref_mags (ndarray[float]): reference magnetization :math:`N \times P`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    factor = 2/params.mag_saturations*_scaling(ref_mags, params.aniso_exponents)
    return factor[..., np.newaxis]*params.anisotropies*m


def interlayer_exchange_field(m, params):
    r"""interlayer_exchange_field

    Exchange field between the same sublattice of neighbouring layers,
    for the :math:`i^\mathrm{th}` layer

    .. math::

        \mathbf{B}_{\mathrm{ex}, i} = \frac{2}{M_{s,i} \Delta z_i^2}
            \left(A_{i}^{i-1}\left(\mathbf{m}_{i-1}-\mathbf{m}_{i}\right)
            + A_i^{i+1}\left(\mathbf{m}_{i+1}-\mathbf{m}_{i}\right) \right)

    with the thicknesses :math:`\Delta z` and the directional exchange
    stiffnesses :math:`A` of the layers, see
    :meth:`~udkm1Dsim.simulations.magnetization.Magnetization.get_directional_exchange_stiffnesses`.
    Missing neighbours at the top and bottom do not contribute.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    B = np.zeros_like(m)
    if len(m) < 2:
        return B
    es = 2/(params.mag_saturations*params.thicknesses[:, np.newaxis]**2)
    A = params.exch_stiffnesses
    B[1:] += (es[1:]*A[1:, 0, np.newaxis])[..., np.newaxis]*(m[:-1] - m[1:])
    B[:-1] += (es[:-1]*A[:-1, 1, np.newaxis])[..., np.newaxis]*(m[1:] - m[:-1])
    return B


def magnetoelastic_field(m, ref_mags, strains, params):
    r"""magnetoelastic_field

    Magnetoelastic field of the out-of-plane strain :math:`\epsilon_{zz}` of
    the one-dimensional structure. The energy density

    .. math::

        F_\mathrm{me} = \epsilon_{zz}\, m_\mathrm{ref}^{\kappa-2}
            \sum_{k=x,y,z} b_k\, m_k^2

    with the magnetoelastic coupling vector :math:`(b_x, b_y, b_z)` acts as an
    additional strain-dependent anisotropy with the same temperature scaling
    as the anisotropy:

    .. math::

        \mathbf{B}_\mathrm{me} = -\frac{1}{M_s}
            \frac{\partial F_\mathrm{me}}{\partial \mathbf{m}}
            = -\frac{2 \epsilon_{zz}}{M_s}\, m_\mathrm{ref}^{\kappa-2}
            \begin{bmatrix}b_x m_x\\b_y m_y\\b_z m_z\end{bmatrix}

    A scalar coupling :math:`B_1` is :math:`(0, 0, B_1)`. For a (110)
    oriented cubic film the shear coupling :math:`b_2` of the crystal frame
    enters as :math:`(-b_2, 0, b_2)/(2\sqrt{2})`, which gives the field of
    :cite:t:`walz2025`. The reaction of the field on the lattice is the
    :func:`magnetoelastic_stress`.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        ref_mags (ndarray[float]): reference magnetization :math:`N \times P`.
        strains (ndarray[float]): strains of the layers :math:`N`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    factor = -2*strains[:, np.newaxis]/params.mag_saturations \
        * _scaling(ref_mags, params.aniso_exponents)
    return factor[..., np.newaxis]*params.magnetoelastic_couplings*m


def magnetoelastic_stress(m, ref_mags, params):
    r"""magnetoelastic_stress

    Magnetoelastic (magnetostrictive) stress of the magnetic layers, the
    derivative of the energy density of the :func:`magnetoelastic_field`
    with respect to the strain, summed over the sublattices :math:`a` of a
    layer:

    .. math::

        \sigma_\mathrm{me} = \frac{\partial F_\mathrm{me}}
            {\partial \epsilon_{zz}} = \sum_a m_{\mathrm{ref},a}^{\kappa_a-2}
            \sum_{k=x,y,z} b_{a,k}\, m_{a,k}^2

    It is the reaction of the magnetization on the lattice
    (:cite:t:`suhl1998`): a positive stress contracts the layer. Since field
    and stress derive from the same energy, the coupled dynamics of
    magnetization and lattice conserve the total energy without damping.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        ref_mags (ndarray[float]): reference magnetization :math:`N \times P`.
        params (MagneticParameters): material parameters.

    Returns:
        sigma (ndarray[float]): stress :math:`N` [Pa].

    """
    scale = _scaling(ref_mags, params.aniso_exponents)*params.active
    return np.einsum('np,npk,npk->n', scale, params.magnetoelastic_couplings, m**2)


def effective_field(m, ref_mags, H_ext, strains, params):
    r"""effective_field

    Static effective field common to all models

    .. math::

        \mathbf{B} = \mathbf{B}_\mathrm{ext} + \mathbf{B}_\mathrm{A}
            + \mathbf{B}_\mathrm{ex} + \mathbf{B}_\mathrm{me}

    the sum of the :func:`external_field`, the :func:`anisotropy_field`, the
    :func:`interlayer_exchange_field` and the :func:`magnetoelastic_field`.
    The exchange between the sublattices of a layer is model specific and
    added by the right-hand sides.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        ref_mags (ndarray[float]): reference magnetization :math:`N \times P`.
        H_ext (ndarray[float]): external field [T].
        strains (ndarray[float]): strains of the layers :math:`N`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    N, P = m.shape[0:2]
    return (external_field(H_ext, N, P) + anisotropy_field(m, ref_mags, params)
            + interlayer_exchange_field(m, params)
            + magnetoelastic_field(m, ref_mags, strains, params))


def sublattice_exchange_field(m, params):
    r"""sublattice_exchange_field

    Full mean-field exchange field on sublattice :math:`a` due to the other
    sublattices :math:`b` of the same layer

    .. math::

        \mathbf{B}_\mathrm{ex}^{a} = \frac{1}{\mu_a} \sum_{b \neq a}
            J_{ab}\, \mathbf{m}_b

    used by the LLG and iLLG, where the norms are prescribed. The
    intra-sublattice term :math:`J_{aa} \mathbf{m}_a` exerts no torque and is
    left out. Negative :math:`J_{ab}` couple antiferromagnetically.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    if m.shape[1] == 1:
        return np.zeros_like(m)
    J_off = _off_diagonal(params.mf_exch_couplings)
    return np.einsum('nab,nbc->nac', J_off, m)/_safe_moments(params.mag_moments)[..., None]


def transverse_sublattice_exchange_field(m, m_squared, params):
    r"""transverse_sublattice_exchange_field

    Transverse part of the mean-field exchange field of the other sublattices
    for the LLB, :cite:t:`atxitia2012` Eq. (11) and :cite:t:`raposo2022`
    Eq. (eS13),

    .. math::

        \mathbf{B}_{\mathrm{ex},\perp}^{a} = \frac{1}{\mu_a} \sum_{b \neq a}
            J_{ab}\left(\mathbf{m}_b - \frac{(\mathbf{m}_a \cdot
            \mathbf{m}_b)}{m_a^2} \mathbf{m}_a\right)
            = -\frac{1}{\mu_a} \sum_{b \neq a} \frac{J_{ab}}{m_a^2}\,
            \mathbf{m}_a \times (\mathbf{m}_a \times \mathbf{m}_b)

    The longitudinal part of the inter-sublattice exchange is contained in the
    :func:`longitudinal_field`.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        m_squared (ndarray[float]): squared norms :math:`N \times P`.
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    if m.shape[1] == 1:
        return np.zeros_like(m)
    J_off = _off_diagonal(params.mf_exch_couplings)
    # dots[n, a, b] = m_a . m_b, Pi[n, a, b, :] = m_b - (m_a . m_b) m_a / m_a^2
    dots = np.einsum('nac,nbc->nab', m, m)
    Pi = m[:, np.newaxis, :, :] \
        - (dots/m_squared[:, :, np.newaxis])[..., np.newaxis]*m[:, :, np.newaxis, :]
    return np.einsum('nab,nabc->nac', J_off, Pi)/_safe_moments(params.mag_moments)[..., None]


def longitudinal_field(m, m_norm, me, chi, params):
    r"""longitudinal_field

    Longitudinal field of the LLB, :cite:t:`raposo2022` Eqs. (eS14) and
    (eS15), parallel to :math:`\mathbf{m}_a`:

    .. math::

        \mathbf{B}_a^\parallel = \left[-\left(\frac{1}{\chi_a}
            + \sum_{b \neq a}\frac{|J_{ab}|}{\mu_a}\frac{\chi_b}{\chi_a}\right)
            \frac{m_a - m_{e,a}}{m_{e,a}}
            + \sum_{b \neq a}\frac{|J_{ab}|}{\mu_a}\frac{\tau_{ab} - m_{e,b}}
            {m_{e,a}}\right] \mathbf{m}_a

    below the ordering temperature, with the projection
    :math:`\tau_{ab} = |\mathbf{m}_a \cdot \mathbf{m}_b|/m_a` of the other
    sublattice onto :math:`\mathbf{m}_a`, and

    .. math::

        \mathbf{B}_a^\parallel = \left[-\left(\frac{1}{\chi_a}
            + \sum_{b \neq a}\frac{|J_{ab}|}{\mu_a}\frac{\chi_b}{\chi_a}\right)
            + \sum_{b \neq a}\frac{|J_{ab}|}{\mu_a}\frac{\tau_{ab}}{m_a}\right]
            \mathbf{m}_a

    at and above it, where :math:`m_{e,a} = 0`. It pulls the norm of every
    sublattice towards its equilibrium :math:`m_{e,a}(T)` with the
    longitudinal susceptibility :math:`\chi_a(T)` [1/T] and carries the
    longitudinal inter-sublattice exchange. For a single sublattice it
    reduces to the thermal field :math:`-\frac{1}{\chi}\frac{m - m_e}{m_e}
    \mathbf{m}` of :cite:t:`nieves2014`.

    Args:
        m (ndarray[float]): magnetization vectors :math:`N \times P \times 3`.
        m_norm (ndarray[float]): norms :math:`N \times P`.
        me (ndarray[float]): equilibrium magnetizations :math:`N \times P`.
        chi (ndarray[float]): longitudinal susceptibilities
            :math:`N \times P` [1/T].
        params (MagneticParameters): material parameters.

    Returns:
        B (ndarray[float]): field :math:`N \times P \times 3` [T].

    """
    N, P = m_norm.shape
    mu = _safe_moments(params.mag_moments)
    m_safe = np.maximum(m_norm, MIN_MAG)
    J_off = np.abs(_off_diagonal(params.mf_exch_couplings))
    chi_safe = np.where(chi != 0, chi, np.inf)
    coef = np.zeros((N, P))
    for a in range(P):
        below = me[:, a] > 1e-6
        me_safe = np.where(below, me[:, a], 1.0)
        pref = 1/chi_safe[:, a]
        cross_term = np.zeros(N)
        for b in range(P):
            if b == a:
                continue
            Jab = params.active[:, b]*J_off[:, a, b]/mu[:, a]
            pref = pref + Jab*chi[:, b]/chi_safe[:, a]
            tau = np.abs(np.einsum('ni,ni->n', m[:, a], m[:, b]))/m_safe[:, a]
            cross_term += np.where(below, Jab*(tau - me[:, b])/me_safe, Jab*tau/m_safe[:, a])
        coef[:, a] = np.where(below, -pref*(m_norm[:, a] - me[:, a])/me_safe, -pref) + cross_term
    return coef[..., np.newaxis]*m


def exchange_relaxation_torque(m_norm, B_par, alpha_par, params):
    r"""exchange_relaxation_torque

    Exchange-relaxation torque of the extended LLB, :cite:t:`raposo2022`
    Eq. (5) and (eS21), between the two sublattices :math:`i` and :math:`j`
    of a layer

    .. math::

        \boldsymbol{\tau}_i^\mathrm{NE} = \gamma' \lambda_\mathrm{ex}
            \alpha_i^\parallel\, \frac{x_i \mu_i m_i + x_j \mu_j m_j}
            {\mu_i m_i\, \mu_j m_j}\,
            \left(\mu_i \mathbf{B}_i^\parallel - \mu_j \mathbf{B}_j^\parallel
            \right)

    with the concentrations :math:`x_i`, the atomic moments :math:`\mu_i`,
    the longitudinal fields :math:`\mathbf{B}^\parallel` and the
    exchange-relaxation rate :math:`\lambda_\mathrm{ex}` of the layer. It
    transfers angular momentum directly between the sublattices instead of to
    the bath (:cite:t:`mentink2012`, :cite:t:`baryakhtar2013`), which is what
    reverses a quenched sublattice in the all-optical switching of
    ferrimagnets. The driving vector is the same for both sublattices up to
    its sign, the prefactor carries the longitudinal damping of the
    respective sublattice, so the total moment is not exactly conserved -
    this is the construction of the reference. The bracket diverges as
    :math:`1/m_i` when a sublattice is quenched, which drives the reversal
    and requires a fixed-step integrator; it is only regularized by
    :data:`MIN_MAG` against a division by zero. The torque is zero for layers
    without two active sublattices or with a zero rate.

    Args:
        m_norm (ndarray[float]): norms :math:`N \times P`.
        B_par (ndarray[float]): longitudinal fields
            :math:`N \times P \times 3` [T].
        alpha_par (ndarray[float]): longitudinal damping :math:`N \times P`.
        params (MagneticParameters): material parameters.

    Returns:
        torque (ndarray[float]): :math:`N \times P \times 3` [1/s].

    """
    torque = np.zeros_like(B_par)
    N, P = m_norm.shape
    rates = params.exch_relax_rates
    if P != 2 or not np.any(rates != 0.0):
        return torque
    active = params.active
    pair = (active[:, 0] != 0.0) & (active[:, 1] != 0.0) & (rates != 0.0)
    m_safe = np.maximum(m_norm, MIN_MAG)
    mu = params.mag_moments
    x = params.concentrations
    num = x[:, 0]*mu[:, 0]*m_safe[:, 0] + x[:, 1]*mu[:, 1]*m_safe[:, 1]
    den = np.maximum(mu[:, 0]*m_safe[:, 0]*mu[:, 1]*m_safe[:, 1], 1e-300)
    D = mu[:, 0, np.newaxis]*B_par[:, 0, :] - mu[:, 1, np.newaxis]*B_par[:, 1, :]
    base = np.where(pair, abs(GAMMA_E)*rates*num/den, 0.0)
    torque[:, 0, :] = (base*alpha_par[:, 0])[:, np.newaxis]*D
    torque[:, 1, :] = -(base*alpha_par[:, 1])[:, np.newaxis]*D
    return torque


# right-hand sides


def llg_rhs(t, y, inputs, params, strains=None):
    r"""llg_rhs

    Right-hand side of the Landau-Lifshitz-Gilbert equation in its
    Landau-Lifshitz form for the unit vector :math:`\mathbf{n}_a` of each
    sublattice of each layer

    .. math::

        \frac{d\mathbf{n}_a}{dt} = \frac{\gamma_e}{1+\alpha_a^2}\left(
            \mathbf{n}_a \times \mathbf{B}_a
            + \alpha_a\, \mathbf{n}_a \times (\mathbf{n}_a \times
            \mathbf{B}_a)\right)

    with the Gilbert damping :math:`\alpha_a` and :math:`\gamma_e = -1.761
    \times 10^{11}` rad/(s T). The field is the :func:`effective_field` plus
    the :func:`sublattice_exchange_field`, evaluated for the magnetization
    :math:`\mathbf{m}_a = m_a(t)\,\mathbf{n}_a` with the norm :math:`m_a(t)`
    from the inputs.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened unit vectors :math:`N \times P \times 3`.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.
        strains (ndarray[float], optional): strains of the layers :math:`N`,
            which replace the ``strain_map`` of the inputs, e.g. from the
            coupled lattice dynamics. Defaults to None.

    Returns:
        dydt (ndarray[float]): flattened temporal derivative.

    """
    N, P = params.active.shape
    H_ext, norms, _, input_strains = interpolate_inputs(t, inputs)
    strains = input_strains if strains is None else strains
    n = _normalize(y.reshape(N, P, 3))
    m = norms[..., np.newaxis]*n
    B = effective_field(m, norms, H_ext, strains, params) + sublattice_exchange_field(m, params)
    alpha = params.gilbert_dampings
    precession = np.cross(n, B)
    damping = alpha[..., np.newaxis]*np.cross(n, precession)
    dndt = (GAMMA_E*params.active/(1 + alpha**2))[..., np.newaxis]*(precession + damping)
    return dndt.ravel()


def illg_rhs(t, y, inputs, params, strains=None):
    r"""illg_rhs

    Right-hand side of the inertial Landau-Lifshitz-Gilbert equation

    .. math::

        \frac{d\mathbf{n}}{dt} = \gamma_e\, \mathbf{n} \times \mathbf{B}
            + \alpha\, \mathbf{n} \times \left(\frac{d\mathbf{n}}{dt}
            + \tau \frac{d^2\mathbf{n}}{dt^2}\right)

    of :cite:t:`ciornei2011`, split into two first-order equations for the
    unit vector :math:`\mathbf{n}` and its velocity
    :math:`\mathbf{v} = d\mathbf{n}/dt` of each sublattice:

    .. math::

        \frac{d\mathbf{n}}{dt} & = \mathbf{v} \\
        \frac{d\mathbf{v}}{dt} & = \frac{1}{\alpha \tau}\left(
            \gamma_e\, \mathbf{n} \times (\mathbf{n} \times \mathbf{B})
            - \alpha \mathbf{v} - \mathbf{n} \times \mathbf{v}\right)
            - \mathbf{n}\, |\mathbf{v}|^2

    The last term keeps :math:`|\mathbf{n}| = 1`. For :math:`\tau \rightarrow
    0` the velocity relaxes to the Landau-Lifshitz-Gilbert value, the free
    nutation frequency is :math:`1/(\alpha\tau)`. The field is the same as in
    :func:`llg_rhs`.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened unit vectors and velocities
            :math:`2 \times N \times P \times 3`.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.
        strains (ndarray[float], optional): strains of the layers :math:`N`,
            which replace the ``strain_map`` of the inputs, e.g. from the
            coupled lattice dynamics. Defaults to None.

    Returns:
        dydt (ndarray[float]): flattened temporal derivative.

    """
    N, P = params.active.shape
    H_ext, norms, _, input_strains = interpolate_inputs(t, inputs)
    strains = input_strains if strains is None else strains
    state = y.reshape(2, N, P, 3)
    n = _normalize(state[0])
    v = state[1]
    m = norms[..., np.newaxis]*n
    B = effective_field(m, norms, H_ext, strains, params) + sublattice_exchange_field(m, params)
    alpha = params.gilbert_dampings[..., np.newaxis]
    # inactive sublattices have no damping or inertia, guard the division
    inertia = np.where(params.active > 0, params.gilbert_dampings*params.inertial_times,
                       1.0)[..., np.newaxis]
    torque = GAMMA_E*np.cross(n, np.cross(n, B))
    dvdt = (torque - alpha*v - np.cross(n, v))/inertia - n*np.sum(v**2, axis=2)[..., np.newaxis]
    return (np.stack((v, dvdt))*params.active[np.newaxis, :, :, np.newaxis]).ravel()


def llb_rhs(t, y, inputs, params, strains=None):
    r"""llb_rhs

    Right-hand side of the two-sublattice Landau-Lifshitz-Bloch equation in
    the form of :cite:t:`raposo2022` Eq. (eS7) for the magnetization
    :math:`\mathbf{m}_a` of each sublattice of each layer

    .. math::

        \frac{d\mathbf{m}_a}{dt} = \gamma_e \left(\mathbf{m}_a \times
            \mathbf{B}_a + \frac{\alpha_a^\perp}{m_a^2}\, \mathbf{m}_a \times
            (\mathbf{m}_a \times \mathbf{B}_a)
            - \frac{\alpha_a^\parallel}{m_a^2}\, (\mathbf{m}_a \cdot
            \mathbf{B}_a)\, \mathbf{m}_a\right) + \boldsymbol{\tau}_a^\mathrm{NE}

    with the precession, the transverse and the longitudinal relaxation and
    the optional :func:`exchange_relaxation_torque`. The field is the
    :func:`effective_field` plus the :func:`transverse_sublattice_exchange_field`
    and the :func:`longitudinal_field`. The equilibrium magnetizations, the
    damping parameters :math:`\alpha^\parallel`, :math:`\alpha^\perp` and the
    susceptibilities depend on the temperature only and are interpolated from
    the :func:`~udkm1Dsim.simulations.kernels.mean_field.equilibrium_tables` of
    the layers: quantum with Brillouin functions for finite effective spins
    (:cite:t:`nieves2014`), classical with Langevin functions for infinite ones.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened magnetization vectors
            :math:`N \times P \times 3`.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.
        strains (ndarray[float], optional): strains of the layers :math:`N`,
            which replace the ``strain_map`` of the inputs, e.g. from the
            coupled lattice dynamics. Defaults to None.

    Returns:
        dydt (ndarray[float]): flattened temporal derivative.

    """
    N, P = params.active.shape
    H_ext, _, temps, input_strains = interpolate_inputs(t, inputs)
    strains = input_strains if strains is None else strains
    m = y.reshape(N, P, 3)
    eq = interpolate_tables(params.temp_grid, params.tables, temps)
    me = eq[..., TABLE['mag']]
    alpha_par = eq[..., TABLE['alpha_par']]
    alpha_perp = eq[..., TABLE['alpha_perp']]
    chi = eq[..., TABLE['chi']]
    m_norm = np.sqrt(np.sum(m**2, axis=2))
    m_squared = np.maximum(m_norm, MIN_MAG)**2

    B = effective_field(m, me, H_ext, strains, params)
    B += transverse_sublattice_exchange_field(m, m_squared, params)
    B_par = longitudinal_field(m, m_norm, me, chi, params)
    B += B_par

    precession = np.cross(m, B)
    transverse = (alpha_perp/m_squared)[..., np.newaxis]*np.cross(m, precession)
    longitudinal = (alpha_par/m_squared*np.einsum('npi,npi->np', m, B))[..., np.newaxis]*m
    dmdt = GAMMA_E*(precession + transverse - longitudinal)
    dmdt += exchange_relaxation_torque(m_norm, B_par, alpha_par, params)
    return (params.active[..., np.newaxis]*dmdt).ravel()


RHS = {'llg': llg_rhs, 'illg': illg_rhs, 'llb': llb_rhs}


# integration


def integrate_rk4(fun, y0, delays, max_step, args):
    r"""integrate_rk4

    Fixed-step classical Runge-Kutta integration of ``dy/dt = fun(t, y,
    *args)`` from delay to delay, in sub-steps no longer than ``max_step``.
    The exchange-relaxation torque of the LLB runs through a :math:`1/m`
    singularity when a sublattice is quenched, which a fixed step carries
    through in one step whereas an adaptive solver resolves it, walks into
    the fixed point :math:`m = 0` and stays there.

    Args:
        fun (callable): right-hand side.
        y0 (ndarray[float]): initial state.
        delays (ndarray[float]): delays range of simulation [s].
        max_step (float): largest sub-step [s], ``None`` for one step per
            delay interval.
        args (tuple): additional arguments of ``fun``.

    Returns:
        y (ndarray[float]): states :math:`M \times n` at the delays.

    """
    M = len(delays)
    y = np.array(y0, dtype=float)
    result = np.empty((M, y.size))
    result[0] = y
    for m in range(1, M):
        t0, t1 = delays[m-1], delays[m]
        span = t1 - t0
        if max_step is None or not np.isfinite(max_step):
            steps = 1
        else:
            steps = max(1, int(np.ceil(abs(span)/max_step)))
        h = span/steps
        for s in range(steps):
            t = t0 + s*h
            k1 = fun(t, y, *args)
            k2 = fun(t + 0.5*h, y + 0.5*h*k1, *args)
            k3 = fun(t + 0.5*h, y + 0.5*h*k2, *args)
            k4 = fun(t + h, y + h*k3, *args)
            y = y + h/6.0*(k1 + 2.0*k2 + 2.0*k3 + k4)
        result[m] = y
    return result


def solve(model, init_state, inputs, params, ode_options, backend_options=None,
          progress_bar=False):
    r"""solve

    Solves the magnetization dynamics of the given ``model`` for all magnetic
    layers and their sublattices, by ``scipy.integrate.solve_ivp`` or, if the
    ``method`` of the ``backend_options`` is ``rk4``, by the fixed-step
    :func:`integrate_rk4`.

    Args:
        model (str): one of ``llg``, ``illg`` or ``llb``, see :data:`RHS`.
        init_state (ndarray[float]): initial state - cartesian
            :math:`N \times P \times 3` magnetization for ``llg`` and ``llb``
            and :math:`2 \times N \times P \times 3` for ``illg`` holding the
            unit vectors and their velocities.
        inputs (Inputs): time-dependent inputs on the delay grid.
        params (MagneticParameters): material parameters of the magnetic
            layers.
        ode_options (dict): options for scipy solve_ivp ode solver.
        backend_options (dict, optional): ``method`` is either ``rk45``
            (adaptive ``solve_ivp`` configured through ``ode_options``,
            default) or ``rk4`` (fixed step) and ``max_step`` the largest time
            step of ``rk4`` in seconds, ``None`` for one step per requested
            delay. Defaults to None.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.

    Returns:
        magnetization_map (ndarray[float]): cartesian spatio-temporal
        magnetization map :math:`M \times N \times P \times 3` of the magnetic
        layers.

    """
    options = {'method': 'rk45', 'max_step': None}
    options.update(backend_options or {})
    if options['method'] not in ('rk45', 'rk4'):
        raise ValueError('method of backend_options must be either \'rk45\' or \'rk4\'!')
    rhs = RHS[model]
    delays = inputs.delays
    M = len(delays)
    N, P = params.active.shape
    init_state = np.asarray(init_state, dtype=float)

    if progress_bar:
        pbar = tqdm(total=100)
        step = abs(delays[-1] - delays[0])/100
        state = {'done': 0}

        def fun(t, y, inputs, params):
            done = int((t - delays[0])/step) if step > 0 else 0
            if done > state['done']:
                pbar.update(done - state['done'])
                pbar.set_description(f'Delay = {t*1e12:.3f} ps')
                state['done'] = done
            return rhs(t, y, inputs, params)
    else:
        pbar = None
        fun = rhs

    if options['method'] == 'rk4':
        y = integrate_rk4(fun, init_state.ravel(), delays, options['max_step'], (inputs, params))
    else:
        sol = solve_ivp(fun, [delays[0], delays[-1]], init_state.ravel(), args=(inputs, params),
                        t_eval=delays, **ode_options)
        if not sol.success:
            raise RuntimeError('solve_ivp failed: ' + sol.message)
        y = sol.y.T
    if pbar is not None:
        pbar.close()

    if model == 'llb':
        magnetization_map = y.reshape([M, N, P, 3])
    else:
        # llg and illg: rescale the unit vectors by the given norm
        if model == 'illg':
            y = y.reshape([M, 2, N, P, 3])[:, 0]
        else:
            y = y.reshape([M, N, P, 3])
        norms = np.sqrt(np.sum(y**2, axis=3))
        norms[norms < MIN_MAG] = 1.0
        magnetization_map = y/norms[..., np.newaxis]*inputs.norm_map[..., np.newaxis]

    return magnetization_map*params.active[np.newaxis, :, :, np.newaxis]


# helpers


def _safe_moments(mag_moments):
    """atomic moments as divisors: a vanishing moment yields a vanishing
    field instead of a division by zero. The moments are of the order of
    1e-23 J/T, far below the norm floor MIN_MAG, so they must not be floored."""
    mag_moments = np.asarray(mag_moments, dtype=float)
    return np.where(mag_moments > 0, mag_moments, np.inf)


def _off_diagonal(matrices):
    """copies of the matrices with zeroed diagonals"""
    result = np.array(matrices, dtype=float, copy=True)
    P = result.shape[-1]
    result[..., np.arange(P), np.arange(P)] = 0.0
    return result


def _scaling(ref_mags, exponents):
    """temperature scaling m_ref^(kappa-2) of the anisotropy and
    magnetoelastic fields, with the reference magnetization floored to avoid
    a division by zero for kappa < 2"""
    return np.power(np.maximum(ref_mags, MIN_MAG), exponents - 2)


def _normalize(n):
    """unit vectors of the given vectors, leaving zero vectors untouched"""
    norms = np.sqrt(np.sum(n**2, axis=-1))
    norms[norms < MIN_MAG] = 1.0
    return n/norms[..., np.newaxis]
