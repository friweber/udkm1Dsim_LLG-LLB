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

r"""Scipy-based kernel for the coupled magnetoelastic dynamics.

The magnetization dynamics of
:mod:`~udkm1Dsim.simulations.kernels.magnetization_scipy` and the linear
chain of masses and springs of
:mod:`~udkm1Dsim.simulations.kernels.phonon_scipy` are integrated as *one*
system of ordinary differential equations, so that they act on each other
in both directions:

* **lattice** :math:`\rightarrow` **magnetization**: the strain
  :math:`\epsilon_i = (x_{i+1} - x_i)/d_i` of the current shifts of the
  layers enters the
  :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_field`,
* **magnetization** :math:`\rightarrow` **lattice**: the change of the
  :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_stress`
  :math:`\Delta\sigma_i = \sigma_\mathrm{me}(t) - \sigma_\mathrm{me}(t_0)`
  of the current magnetization exerts the force

  .. math::

      F_i^\mathrm{me} = A\,(\Delta\sigma_i - \Delta\sigma_{i-1})

  on the masses, with the :data:`~udkm1Dsim.simulations.kernels.phonon_scipy.UNIT_AREA`
  :math:`A` of the chain.

Field and stress derive from the same energy density, hence the coupled
equations conserve the sum of the elastic, kinetic and magnetic energy
without damping, and every dissipation of the lattice - the radiation of
sound into the substrate, the ``phonon_damping`` and the ``phonon_viscosity``
- damps the magnetization: this is the magnetoelastic contribution to the
Gilbert damping of :cite:t:`suhl1998`, which here is not a parameter but
results from the time-resolved, non-local memory of the lattice.

Instead of the dynamic chain the lattice can follow the magnetization
quasi-statically: the strain of every layer is then the sum of its free
thermal expansion and of the magnetostriction
:math:`-\Delta\sigma_i/C_i` with the elastic constant
:math:`C_i = \rho_i v_i^2`, which is the limit of a lattice that is fast
compared to the magnetization.

"""

__all__ = ['DISPLACEMENT_SCALE', 'CoupledSystem', 'magnetization_and_reference',
           'magnetoelastic_force', 'chain_strains', 'coupled_rhs', 'quasi_static_strains',
           'quasi_static_rhs', 'solve']

__docformat__ = 'restructuredtext'

from collections import namedtuple

import numpy as np
from scipy.integrate import solve_ivp
from tqdm.auto import tqdm

from . import magnetization_scipy as mag_kernel
from .mean_field import TABLE, interpolate_tables
from .phonon_scipy import (
    UNIT_AREA,
    force_from_damping,
    force_from_spring,
    force_from_viscosity,
)

# the shifts of the layers are integrated in picometers, which brings them
# onto the same scale as the magnetization for the error control
DISPLACEMENT_SCALE = 1e-12

CoupledSystem = namedtuple('CoupledSystem', [
    'model', 'inputs', 'params', 'mag_idx', 'L', 'delays', 'heat_forces', 'heat_strains',
    'damping', 'spring_consts', 'viscous_consts', 'masses', 'thicknesses', 'elastic_consts',
    'stress0', 'back_action'])
CoupledSystem.__doc__ = r"""Everything the coupled right-hand sides need.

Attributes:
    model (str): magnetization model ``llg``, ``illg`` or ``llb``.
    inputs (Inputs): time-dependent inputs of the magnetic layers, see
        :class:`~udkm1Dsim.simulations.kernels.magnetization_scipy.Inputs`.
        Their ``strain_map`` is not used.
    params (MagneticParameters): parameters of the :math:`N` magnetic layers.
    mag_idx (ndarray[int]): indices of the magnetic layers in the chain
        :math:`N`.
    L (int): number of layers of the chain.
    delays (ndarray[float]): delays [s].
    heat_forces (ndarray[float]): forces of the thermal expansion
        :math:`L \times M` [N], unused in the quasi-static case.
    heat_strains (ndarray[float]): strains of the free thermal expansion
        :math:`M \times L`, only used in the quasi-static case.
    damping (ndarray[float]): phonon damping of the layers :math:`L`.
    spring_consts (ndarray[float]): spring constants :math:`L \times J`.
    viscous_consts (ndarray[float]): viscous constants :math:`L` [kg/s].
    masses (ndarray[float]): masses of the layers :math:`L` [kg].
    thicknesses (ndarray[float]): thicknesses of the layers :math:`L` [m].
    elastic_consts (ndarray[float]): elastic constants :math:`C = \rho v^2`
        of the layers :math:`L` [Pa].
    stress0 (ndarray[float]): magnetoelastic stress of the initial state of
        the magnetic layers :math:`N` [Pa], the reference of the stress.
    back_action (boolean): whether the magnetization acts on the lattice.

"""


def magnetization_and_reference(t, y_mag, model, inputs, params):
    r"""magnetization_and_reference

    Magnetization vectors :math:`\mathbf{m}` and reference magnetizations
    :math:`m_\mathrm{ref}` of the temperature scaling of the anisotropy and
    magnetoelastic coupling from the state of the magnetization model: the
    given norm times the unit vector for the LLG and iLLG, the state itself
    and the equilibrium magnetization for the LLB.

    Args:
        t (float): time [s].
        y_mag (ndarray[float]): flattened state of the magnetization model.
        model (str): magnetization model ``llg``, ``illg`` or ``llb``.
        inputs (Inputs): time-dependent inputs of the magnetic layers.
        params (MagneticParameters): parameters of the magnetic layers.

    Returns:
        (tuple):
        - *m (ndarray[float])* - magnetization :math:`N \times P \times 3`.
        - *ref_mags (ndarray[float])* - reference magnetization
          :math:`N \times P`.

    """
    N, P = params.active.shape
    _, norms, temps, _ = mag_kernel.interpolate_inputs(t, inputs)
    if model == 'llb':
        m = y_mag.reshape(N, P, 3)
        eq = interpolate_tables(params.temp_grid, params.tables, temps)
        return m, eq[..., TABLE['mag']]
    if model == 'illg':
        n = y_mag.reshape(2, N, P, 3)[0]
    else:
        n = y_mag.reshape(N, P, 3)
    return norms[..., np.newaxis]*mag_kernel._normalize(n), norms


def magnetoelastic_force(stress, L, mag_idx):
    r"""magnetoelastic_force

    Force of the magnetoelastic stress change :math:`\Delta\sigma` of the
    magnetic layers on the masses of the chain

    .. math::

        F_i^\mathrm{me} = A\,(\Delta\sigma_i - \Delta\sigma_{i-1})

    the reaction of the strain in the energy density
    :math:`\Delta\sigma_i\,\epsilon_i`, with the unit area :math:`A` of the
    chain. The last layer has a free end and no strain, so its stress does
    not act.

    Args:
        stress (ndarray[float]): stress change of the magnetic layers
            :math:`N` [Pa].
        L (int): number of layers of the chain.
        mag_idx (ndarray[int]): indices of the magnetic layers :math:`N`.

    Returns:
        F (ndarray[float]): force :math:`L` [N].

    """
    sigma = np.zeros(L)
    sigma[mag_idx] = stress
    sigma[-1] = 0.0
    F = UNIT_AREA*sigma
    F[1:] -= UNIT_AREA*sigma[:-1]
    return F


def chain_strains(x, thicknesses):
    r"""chain_strains

    Strains :math:`\epsilon_i = (x_{i+1} - x_i)/d_i` of the layers of the
    chain from their shifts, zero for the last layer, as in
    :meth:`~udkm1Dsim.simulations.phonons.PhononNum.calc_strain_map`.

    Args:
        x (ndarray[float]): shifts of the layers :math:`L` [m].
        thicknesses (ndarray[float]): thicknesses :math:`L` [m].

    Returns:
        strains (ndarray[float]): strains :math:`L`.

    """
    strains = np.zeros_like(x)
    strains[:-1] = np.diff(x)/thicknesses[:-1]
    return strains


def coupled_rhs(t, y, system):
    r"""coupled_rhs

    Right-hand side of the coupled equations of motion of the chain and of
    the magnetization. The state holds the shifts of the layers in units of
    :data:`DISPLACEMENT_SCALE`, their velocities [m/s] and the state of the
    magnetization model. The acceleration of the layers is

    .. math::

        m_i\ddot{x}_i = F_i^{spring} + F_i^{damp} + F_i^{visc}
            + F_i^{heat}(t) + F_i^\mathrm{me}(\mathbf{m}(t))

    see :func:`~udkm1Dsim.simulations.kernels.phonon_scipy.odefunc` and
    :func:`magnetoelastic_force`, and the magnetization follows the
    right-hand side of its model with the strains of the current shifts, see
    :func:`chain_strains`.

    Args:
        t (float): time [s].
        y (ndarray[float]): state.
        system (CoupledSystem): coupled system.

    Returns:
        dydt (ndarray[float]): temporal derivative of the state.

    """
    L = system.L
    x = y[0:L]*DISPLACEMENT_SCALE
    v = y[L:2*L]
    y_mag = y[2*L:]
    strains = chain_strains(x, system.thicknesses)[system.mag_idx]

    dmag = mag_kernel.RHS[system.model](t, y_mag, system.inputs, system.params,
                                        strains=strains)

    force = (force_from_damping(v, system.damping, system.masses)
             + force_from_spring(np.r_[np.diff(x), 0], np.r_[0, np.diff(x)],
                                 system.spring_consts)
             + system.heat_forces[:, _delay_index(t, system.delays)])
    if system.viscous_consts is not None:
        force += force_from_viscosity(v, system.viscous_consts)
    if system.back_action:
        m, ref_mags = magnetization_and_reference(t, y_mag, system.model, system.inputs,
                                                    system.params)
        stress = mag_kernel.magnetoelastic_stress(m, ref_mags, system.params) - system.stress0
        force += magnetoelastic_force(stress, L, system.mag_idx)

    return np.concatenate((v/DISPLACEMENT_SCALE, force/system.masses, dmag))


def quasi_static_strains(t, y_mag, system):
    r"""quasi_static_strains

    Strains of the magnetic layers for a lattice that follows the
    magnetization instantaneously: the free thermal expansion plus the
    magnetostriction

    .. math::

        \epsilon_i = \epsilon_i^\mathrm{heat}(t) - \frac{\Delta\sigma_i}{C_i}

    with the elastic constants :math:`C_i`.

    Args:
        t (float): time [s].
        y_mag (ndarray[float]): flattened state of the magnetization model.
        system (CoupledSystem): coupled system.

    Returns:
        (tuple):
        - *strains (ndarray[float])* - strains of the magnetic layers
          :math:`N`.
        - *stress (ndarray[float])* - stress change of the magnetic layers
          :math:`N` [Pa].

    """
    idx, w = mag_kernel.time_weights(t, system.delays)
    heat = system.heat_strains[idx] if w == 0 \
        else (1 - w)*system.heat_strains[idx] + w*system.heat_strains[idx+1]
    strains = heat[system.mag_idx].copy()
    stress = np.zeros(len(system.mag_idx))
    if system.back_action:
        m, ref_mags = magnetization_and_reference(t, y_mag, system.model, system.inputs,
                                                    system.params)
        stress = mag_kernel.magnetoelastic_stress(m, ref_mags, system.params) - system.stress0
        strains -= stress/system.elastic_consts[system.mag_idx]
    return strains, stress


def quasi_static_rhs(t, y, system):
    r"""quasi_static_rhs

    Right-hand side of the magnetization with the :func:`quasi_static_strains`
    of a lattice that follows the magnetization instantaneously. The state is
    the state of the magnetization model only.

    Args:
        t (float): time [s].
        y (ndarray[float]): state of the magnetization model.
        system (CoupledSystem): coupled system.

    Returns:
        dydt (ndarray[float]): temporal derivative of the state.

    """
    strains, _ = quasi_static_strains(t, y, system)
    return mag_kernel.RHS[system.model](t, y, system.inputs, system.params, strains=strains)


def solve(init_state, system, quasi_static, ode_options, backend_options=None,
          progress_bar=False):
    r"""solve

    Solves the coupled magnetoelastic dynamics by
    ``scipy.integrate.solve_ivp`` or, if the ``method`` of the
    ``backend_options`` is ``rk4``, by the fixed-step
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.integrate_rk4`.

    Args:
        init_state (ndarray[float]): initial state of the magnetization model.
        system (CoupledSystem): coupled system.
        quasi_static (boolean): whether the lattice follows the magnetization
            quasi-statically, see :func:`quasi_static_rhs`, instead of the
            dynamic chain, see :func:`coupled_rhs`. The shifts of the chain
            start at rest at zero.
        ode_options (dict): options for scipy solve_ivp ode solver.
        backend_options (dict, optional): ``method`` - ``rk45`` (adaptive
            ``solve_ivp``, default) or ``rk4`` (fixed step) - and
            ``max_step`` of ``rk4`` [s]. Defaults to None.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.

    Returns:
        (tuple):
        - *strain_map (ndarray[float])* - strains of all layers
          :math:`M \times L`.
        - *velocities (ndarray[float])* - velocities of all layers
          :math:`M \times L` [m/s], zero in the quasi-static case.
        - *mag_map (ndarray[float])* - cartesian magnetization map of the
          magnetic layers :math:`M \times N \times P \times 3`.
        - *stress_map (ndarray[float])* - magnetoelastic stress change of the
          magnetic layers :math:`M \times N` [Pa].

    """
    options = {'method': 'rk45', 'max_step': None}
    options.update(backend_options or {})
    if options['method'] not in ('rk45', 'rk4'):
        raise ValueError('method of backend_options must be either \'rk45\' or \'rk4\'!')
    delays = system.delays
    M = len(delays)
    L = system.L
    N, P = system.params.active.shape
    init_state = np.asarray(init_state, dtype=float).ravel()
    n_mag = init_state.size

    if quasi_static:
        rhs = quasi_static_rhs
        y0 = init_state
    else:
        rhs = coupled_rhs
        y0 = np.concatenate((np.zeros(2*L), init_state))

    if progress_bar:
        pbar = tqdm(total=100)
        step = abs(delays[-1] - delays[0])/100
        state = {'done': 0}

        def fun(t, y, system):
            done = int((t - delays[0])/step) if step > 0 else 0
            if done > state['done']:
                pbar.update(done - state['done'])
                pbar.set_description(f'Delay = {t*1e12:.3f} ps')
                state['done'] = done
            return rhs(t, y, system)
    else:
        pbar = None
        fun = rhs

    if options['method'] == 'rk4':
        Y = mag_kernel.integrate_rk4(fun, y0, delays, options['max_step'], (system,))
    else:
        sol = solve_ivp(fun, [delays[0], delays[-1]], y0, args=(system,), t_eval=delays,
                        **ode_options)
        if not sol.success:
            raise RuntimeError('solve_ivp failed: ' + sol.message)
        Y = sol.y.T
    if pbar is not None:
        pbar.close()

    Y_mag = Y[:, -n_mag:] if n_mag > 0 else np.zeros((M, 0))
    stress_map = np.zeros((M, N))
    if quasi_static:
        strain_map = system.heat_strains.copy()
        velocities = np.zeros((M, L))
        for k in range(M):
            strains, stress_map[k] = quasi_static_strains(delays[k], Y_mag[k], system)
            strain_map[k, system.mag_idx] = strains
    else:
        X = Y[:, 0:L]*DISPLACEMENT_SCALE
        velocities = Y[:, L:2*L]
        strain_map = np.zeros((M, L))
        strain_map[:, :-1] = np.diff(X, axis=1)/system.thicknesses[np.newaxis, :-1]
        for k in range(M):
            m, ref_mags = magnetization_and_reference(delays[k], Y_mag[k], system.model,
                                                    system.inputs, system.params)
            stress_map[k] = mag_kernel.magnetoelastic_stress(m, ref_mags, system.params) \
                - system.stress0
        if not system.back_action:
            stress_map[:] = 0.0

    mag_map = _magnetization_map(Y_mag, system)
    return strain_map, velocities, mag_map, stress_map


def _magnetization_map(Y_mag, system):
    """cartesian magnetization map of the magnetic layers from the states of
    the magnetization model, as returned by magnetization_scipy.solve"""
    M = len(Y_mag)
    N, P = system.params.active.shape
    if system.model == 'llb':
        mag_map = Y_mag.reshape([M, N, P, 3])
    else:
        if system.model == 'illg':
            y = Y_mag.reshape([M, 2, N, P, 3])[:, 0]
        else:
            y = Y_mag.reshape([M, N, P, 3])
        norms = np.sqrt(np.sum(y**2, axis=3))
        norms[norms < mag_kernel.MIN_MAG] = 1.0
        mag_map = y/norms[..., np.newaxis]*system.inputs.norm_map[..., np.newaxis]
    return mag_map*system.params.active[np.newaxis, :, :, np.newaxis]


def _delay_index(t, delays):
    """index of the last delay not after t, as the thermal forces are held
    constant between the delays like in phonon_scipy.odefunc"""
    idx = int(np.searchsorted(delays, t, side='right')) - 1
    return min(max(idx, 0), len(delays) - 1)
