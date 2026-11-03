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

r"""Scipy-based kernel for the coherent phonon dynamics.

This is the reference implementation of the linear chain of masses and
springs of :cite:t:`herzog2012` and :cite:t:`bojahr2012` and the default
backend of the numerical phonon simulations. For the shift :math:`x_i` of
every layer

.. math::

    m_i\ddot{x}_i = F_i^{spring} + F_i^{damp} + F_i^{heat}(t)

with the :func:`force_from_spring`, the :func:`force_from_damping` and the
:func:`force_from_heat` of the thermal expansion, which is modelled by spacer
sticks and is precomputed on the delay grid. The equations are solved as a
first-order system for the shifts and velocities by
``scipy.integrate.solve_ivp``, the right-hand side is vectorized with
``numpy`` over all layers.

"""

__all__ = ['UNIT_AREA', 'solve', 'odefunc', 'force_from_spring', 'force_from_heat',
           'force_from_damping', 'viscous_constants', 'force_from_viscosity']

__docformat__ = 'restructuredtext'

import numpy as np
from scipy.integrate import solve_ivp
from tqdm.auto import tqdm

from ...helpers import finderb

# unit area to which the masses and spring constants of the layers are
# normalized [m²], see Layer.mass_unit_area
UNIT_AREA = 1e-20


def solve(x0, delays, heat_forces, damping, spring_consts, masses, ode_options,
          progress_bar=False, backend_options=None, viscous_consts=None):
    r"""solve

    Solves the equations of motion of the linear chain for all layers by
    ``scipy.integrate.solve_ivp``.

    Args:
        x0 (ndarray[float]): initial shifts and velocities :math:`2L` [m, m/s].
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion on the
            delay grid :math:`L \times M` [N], see :func:`force_from_heat`.
        damping (ndarray[float]): phonon damping of the layers :math:`L`.
        spring_consts (ndarray[float]): spring constants of the layers
            :math:`L \times J` [N/m, N/m², ...] for the orders :math:`J` of
            the inter-atomic potential.
        masses (ndarray[float]): masses of the layers :math:`L` [kg].
        ode_options (dict): options for scipy solve_ivp ode solver.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.
        backend_options (dict, optional): options of the kernel, unused by
            this one, which is configured through ``ode_options``. Defaults to
            None.
        viscous_consts (ndarray[float], optional): viscous constants of the
            springs :math:`L` [kg/s], see :func:`viscous_constants`. Defaults
            to None for no viscosity.

    Returns:
        X (ndarray[float]): shifts and velocities :math:`M \times 2L` at the
        delays.

    """
    delays = np.asarray(delays, dtype=float)
    L = len(masses)
    spring_consts = np.reshape(spring_consts, (L, -1))

    if progress_bar:  # with tqdm progressbar
        pbar = tqdm()
        pbar.set_description(f'Delay = {delays[0]*1e12:.3f} ps')
        state = [delays[0], abs(delays[-1]-delays[0])/100]
    else:  # without progressbar
        pbar = None
        state = None

    sol = solve_ivp(
        odefunc,
        [delays[0], delays[-1]],
        np.asarray(x0, dtype=float),
        args=(delays, heat_forces, damping, spring_consts, masses, L, pbar, state,
              viscous_consts),
        t_eval=delays,
        **ode_options)

    if pbar is not None:  # close tqdm progressbar if used
        pbar.close()

    if not sol.success:
        raise RuntimeError('solve_ivp failed: ' + sol.message)

    return sol.y.T


def odefunc(t, X, delays, heat_forces, damping, spring_consts, masses, L, pbar=None,
            state=None, viscous_consts=None):
    r"""odefunc

    Right-hand side of the equations of motion. The state

    .. math::

        X(t) = [x(t) \; \dot{x}(t)] \quad \mbox{and } \quad
        \dot{X}(t) = [\dot{x}(t) \; \ddot{x}(t)]

    holds the shifts :math:`x` of all layers followed by their velocities.
    The force of the thermal expansion is held constant between the delays.

    Args:
        t (float): internal time step of the ode solver.
        X (ndarray[float]): internal variable of the ode solver.
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion
            :math:`L \times M` [N].
        damping (ndarray[float]): phonon damping of the layers.
        spring_consts (ndarray[float]): spring constants :math:`L \times J`.
        masses (ndarray[float]): masses of the layers [kg].
        L (int): number of layers.
        pbar (tqdm, optional): tqdm progressbar.
        state (list[float], optional): state variables for progress bar.
        viscous_consts (ndarray[float], optional): viscous constants of the
            springs :math:`L` [kg/s], see :func:`force_from_viscosity`.

    Returns:
        X_prime (ndarray[float]): velocities and accelerations of the layers.

    """
    if pbar is not None:
        # set everything for the tqdm progressbar
        last_t, dt = state
        n = (t - last_t)/dt
        if n >= 1:
            pbar.update(1)
            pbar.set_description(f'Delay = {t*1e12:.3f} ps')
            state[0] = t
        elif n < 0:
            state[0] = t

    x = X[0:L]
    v = X[L:]

    X_prime = np.zeros(2*L)
    # accelerations = derivative of velocities
    X_prime[L:] = (force_from_damping(v, damping, masses)
                   + force_from_spring(np.r_[np.diff(x), 0], np.r_[0, np.diff(x)], spring_consts)
                   + heat_forces[:, finderb(t, delays)].squeeze())
    if viscous_consts is not None:
        X_prime[L:] += force_from_viscosity(v, viscous_consts)
    X_prime[L:] /= masses
    # velocities = derivative of positions
    X_prime[0:L] = v

    return X_prime


def force_from_spring(d_x_right, d_x_left, spring_consts):
    r"""force_from_spring

    Force :math:`F_i^{spring}` acting on each mass due to the displacement
    between the left and right site of that mass

    .. math::

        F_i^{spring} = -k_{i-1}(x_i-x_{i-1}) + k_i(x_{i+1}-x_i)

    where the spring :math:`k_i` connects the layers :math:`i` and
    :math:`i+1` and the last layer has a free end. Higher-order inter-atomic
    potentials enter by

    .. math::

        k_i(x_{i+1}-x_i) = \sum_{j=1}^{J} k_i^j (x_{i+1}-x_i)^j

    where :math:`J` is the order of the spring constants.

    Args:
        d_x_right (ndarray[float]): displacements towards the right
            neighbour :math:`x_{i+1} - x_i`, zero for the last layer.
        d_x_left (ndarray[float]): displacements towards the left neighbour
            :math:`x_i - x_{i-1}`, zero for the first layer.
        spring_consts (ndarray[float]): spring constants :math:`L \times J`.

    Returns:
        F (ndarray[float]): force from springs :math:`L` [N].

    """
    L = len(d_x_right)
    spring_consts = np.reshape(spring_consts, (L, -1))
    order = spring_consts.shape[1]
    # k_i acts on the right displacement of layer i (none for the last layer)
    # and on the left displacement of layer i+1 (none for the first layer)
    coeff_right = np.vstack((spring_consts[0:-1, :], np.zeros((1, order))))
    coeff_left = np.vstack((np.zeros((1, order)), spring_consts[0:-1, :]))
    powers = np.arange(1, order + 1)
    return np.sum(coeff_right*d_x_right[:, np.newaxis]**powers, axis=1) \
        - np.sum(coeff_left*d_x_left[:, np.newaxis]**powers, axis=1)


def force_from_heat(sticks, spring_consts):
    r"""force_from_heat

    Force acting on each mass due to the thermal expansion, which is modelled
    by spacer sticks of length :math:`s_i` inserted into the springs:

    .. math::

        F_i^{heat} = k_{i-1}(s_{i-1}) - k_i(s_i)

    with the same higher orders as in :func:`force_from_spring`.

    Args:
        sticks (ndarray[float]): spacer sticks :math:`M \times L` [m].
        spring_consts (ndarray[float]): spring constants :math:`L \times J`.

    Returns:
        F (ndarray[float]): force from thermal expansion :math:`L \times M`
        [N].

    """
    M, L = np.shape(sticks)
    F = np.zeros([L, M])
    for i in range(M):
        F[:, i] = -force_from_spring(np.r_[sticks[i, 0:L-1], 0], np.r_[0, sticks[i, 0:L-1]],
                                     spring_consts)
    return F


def force_from_damping(v, damping, masses):
    r"""force_from_damping

    Empirical damping force acting on each mass, proportional to its velocity
    :math:`v_i = \dot{x}_i`

    .. math::

        F_i^{damp} = m_i \gamma_i \dot{x}_i

    with the phonon damping :math:`\gamma_i` of the layer.

    Args:
        v (ndarray[float]): velocities of the layers [m/s].
        damping (ndarray[float]): phonon damping of the layers.
        masses (ndarray[float]): masses of the layers [kg].

    Returns:
        F (ndarray[float]): force from damping :math:`L` [N].

    """
    return masses*damping*v


def viscous_constants(viscosities, thicknesses):
    r"""viscous_constants

    Viscous constants :math:`c_i = A\, \eta_i / d_i` of the springs of the
    linear chain from the longitudinal viscosities :math:`\eta_i` [Pa s] and
    thicknesses :math:`d_i` of the layers, normalized to the
    :data:`UNIT_AREA` :math:`A` of the masses. A viscosity adds the stress
    :math:`\sigma_i = \eta_i \dot{\epsilon}_i` of the strain rate, which -
    unlike the ``phonon_damping`` - does not damp a rigid translation of the
    chain and is the damping of the lattice used by :cite:t:`suhl1998`.

    Args:
        viscosities (ndarray[float]): viscosities of the layers :math:`L`
            [Pa s].
        thicknesses (ndarray[float]): thicknesses of the layers :math:`L` [m].

    Returns:
        viscous_consts (ndarray[float]): viscous constants :math:`L` [kg/s].

    """
    return UNIT_AREA*np.asarray(viscosities, dtype=float)/np.asarray(thicknesses, dtype=float)


def force_from_viscosity(v, viscous_consts):
    r"""force_from_viscosity

    Force of the viscous stress :math:`\sigma_i = \eta_i \dot{\epsilon}_i`
    acting on each mass

    .. math::

        F_i^{visc} = c_i(\dot{x}_{i+1}-\dot{x}_i) - c_{i-1}(\dot{x}_i-\dot{x}_{i-1})

    with the viscous constants :math:`c_i` of :func:`viscous_constants`. As
    for the springs, :math:`c_i` connects the layers :math:`i` and
    :math:`i+1` and the last layer has a free end.

    Args:
        v (ndarray[float]): velocities of the layers [m/s].
        viscous_consts (ndarray[float]): viscous constants :math:`L` [kg/s].

    Returns:
        F (ndarray[float]): viscous force :math:`L` [N].

    """
    dv = np.diff(v)
    return force_from_spring(np.r_[dv, 0], np.r_[0, dv],
                             np.reshape(np.asarray(viscous_consts, dtype=float), (-1, 1)))
