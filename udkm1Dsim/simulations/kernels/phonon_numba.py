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

r"""Numba-accelerated kernel for the coherent phonon dynamics.

The kernel solves the same linear chain of masses and springs as
:mod:`~udkm1Dsim.simulations.kernels.phonon_scipy`, which documents the
physics. The right-hand side :func:`rhs` is a plain loop over the layers and
the time integration runs in ``numba``'s nopython mode as well: an adaptive
Dormand-Prince 5(4) Runge-Kutta scheme with the ``rtol`` and ``atol``
semantics of ``scipy.integrate.solve_ivp``, which steps exactly onto every
requested delay, or a fixed-step classical Runge-Kutta scheme selected
through the ``backend_options``. Both are explicit schemes, whose time step
is bounded by the highest eigenfrequency of the chain, see
:func:`stability_time_step`; this bound is applied automatically unless a
``max_step`` is given. All compiled functions are cached on disk.

"""

__all__ = ['solve', 'stability_time_step', 'rhs', 'integrate_rk45', 'integrate_rk4']

__docformat__ = 'restructuredtext'

import numpy as np
from tqdm.auto import tqdm

from . import HAS_NUMBA

if HAS_NUMBA:
    from numba import njit
else:  # pragma: no cover - the kernel is unusable without numba anyway
    def njit(*args, **kwargs):
        def wrap(func):
            return func
        return wrap

# Dormand-Prince 5(4) coefficients
_C = np.array([0.0, 1/5, 3/10, 4/5, 8/9, 1.0, 1.0])
_A = np.array([
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1/5, 0.0, 0.0, 0.0, 0.0, 0.0],
    [3/40, 9/40, 0.0, 0.0, 0.0, 0.0],
    [44/45, -56/15, 32/9, 0.0, 0.0, 0.0],
    [19372/6561, -25360/2187, 64448/6561, -212/729, 0.0, 0.0],
    [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656, 0.0],
    [35/384, 0.0, 500/1113, 125/192, -2187/6784, 11/84],
])
# error coefficients: difference of the 5th and the embedded 4th order weights
_E = np.array([71/57600, 0.0, -71/16695, 71/1920, -17253/339200, 22/525, -1/40])


def solve(x0, delays, heat_forces, damping, spring_consts, masses, ode_options,
          progress_bar=False, backend_options=None, viscous_consts=None):
    r"""solve

    Solves the equations of motion of the linear chain for all layers with a
    ``numba``-compiled adaptive or fixed-step Runge-Kutta integrator. Same
    interface as :func:`~udkm1Dsim.simulations.kernels.phonon_scipy.solve`.

    Args:
        x0 (ndarray[float]): initial shifts and velocities :math:`2L` [m, m/s].
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion on the
            delay grid :math:`L \times M` [N].
        damping (ndarray[float]): phonon damping of the layers :math:`L`.
        spring_consts (ndarray[float]): spring constants of the layers
            :math:`L \times J` for the orders :math:`J` of the inter-atomic
            potential.
        masses (ndarray[float]): masses of the layers :math:`L` [kg].
        ode_options (dict): options of the scipy solve_ivp ode solver, of
            which ``rtol``, ``atol``, ``max_step`` and ``first_step`` are used
            by the adaptive integrator.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.
        backend_options (dict, optional): ``method`` is either ``rk45``
            (adaptive, default) or ``rk4`` (fixed step) and ``max_step`` the
            largest time step in seconds. A ``max_step`` of ``None`` (default)
            uses the :func:`stability_time_step` of the chain, which the
            explicit schemes must not exceed - the error control alone does
            not catch the instability, since the shifts of the layers are of
            the order of picometers and therefore far below the absolute
            tolerance ``atol`` that is set in meters. Defaults to None.
        viscous_consts (ndarray[float], optional): viscous constants of the
            springs :math:`L` [kg/s], see
            :func:`~udkm1Dsim.simulations.kernels.phonon_scipy.viscous_constants`.
            Defaults to None for no viscosity.

    Returns:
        X (ndarray[float]): shifts and velocities :math:`M \times 2L` at the
        delays.

    """
    if not HAS_NUMBA:
        raise RuntimeError('The numba backend requires the optional numba package!')

    options = {'method': 'rk45', 'max_step': None}
    options.update(backend_options or {})
    if options['method'] not in ('rk45', 'rk4'):
        raise ValueError('method of backend_options must be either \'rk45\' or \'rk4\'!')

    delays = np.ascontiguousarray(np.asarray(delays, dtype=float))
    M = len(delays)
    L = len(masses)
    heat_forces = np.ascontiguousarray(np.asarray(heat_forces, dtype=float))
    damping = np.ascontiguousarray(np.asarray(damping, dtype=float))
    spring_consts = np.ascontiguousarray(np.reshape(np.asarray(spring_consts, dtype=float),
                                                    (L, -1)))
    masses = np.ascontiguousarray(np.asarray(masses, dtype=float))
    if viscous_consts is None:
        viscous_consts = np.zeros(L)
    viscous_consts = np.ascontiguousarray(np.asarray(viscous_consts, dtype=float))
    y = np.ascontiguousarray(np.asarray(x0, dtype=float).copy())
    result = np.empty((M, y.size))
    result[0] = y

    rtol = float(ode_options.get('rtol', 1e-3))
    atol = float(ode_options.get('atol', 1e-6))
    max_step = ode_options.get('max_step', np.inf)
    max_step = np.inf if max_step is None else float(max_step)
    if options['max_step'] is not None:
        max_step = min(max_step, float(options['max_step']))
    else:
        max_step = min(max_step, stability_time_step(spring_consts, masses,
                                                     viscous_consts=viscous_consts))
    first_step = ode_options.get('first_step', None)
    h = 0.0 if first_step is None else float(first_step)

    pbar = tqdm(total=M-1) if progress_bar else None

    for m in range(1, M):
        t0, t1 = delays[m-1], delays[m]
        if options['method'] == 'rk4':
            span = t1 - t0
            steps = 1 if not np.isfinite(max_step) else max(1, int(np.ceil(abs(span)/max_step)))
            integrate_rk4(y, t0, t1, steps, delays, heat_forces, damping, spring_consts, masses,
                          viscous_consts)
        else:
            h = integrate_rk45(y, t0, t1, h, rtol, atol, max_step, delays, heat_forces, damping,
                               spring_consts, masses, viscous_consts)
        result[m] = y
        if pbar is not None:
            pbar.update(1)
            pbar.set_description(f'Delay = {t1*1e12:.3f} ps')

    if pbar is not None:
        pbar.close()

    return result


def stability_time_step(spring_consts, masses, fraction=1.0, viscous_consts=None):
    r"""stability_time_step

    Largest time step the explicit Runge-Kutta schemes may take on the
    linear chain. Its highest eigenfrequency is bounded by Gershgorin's
    theorem applied to the dynamical matrix of the harmonic springs

    .. math::

        \omega_\mathrm{max}^2 \leq \max_i \frac{2\,(k_{i-1} + k_i)}{m_i}

    and the stability region of the Dormand-Prince scheme on the imaginary
    axis ends at :math:`h\,\omega \approx 3.3`, so the step
    :math:`h = f/\omega_\mathrm{max}` with :math:`f = 1` keeps every mode of
    the chain stable. The step is a bound on the stability, the accuracy is
    left to the error control.

    Args:
        spring_consts (ndarray[float]): spring constants :math:`L \times J`,
            only the harmonic order is used.
        masses (ndarray[float]): masses of the layers [kg].
        fraction (float, optional): fraction :math:`f` of the stability
            limit. Defaults to 1.0.
        viscous_consts (ndarray[float], optional): viscous constants of the
            springs :math:`L` [kg/s]. Their largest relaxation rate
            :math:`\lambda_\mathrm{max} \leq \max_i 2(c_{i-1}+c_i)/m_i`
            is bounded in the same way and limits the step to
            :math:`2.5\,f/\lambda_\mathrm{max}`, inside the stability
            region of the Dormand-Prince scheme on the negative real axis.
            Defaults to None.

    Returns:
        max_step (float): largest stable time step [s].

    """
    k = np.reshape(np.asarray(spring_consts, dtype=float), (len(masses), -1))[:, 0]
    # k_i connects the layers i and i+1, the last spring is unused
    k_left = np.r_[0.0, k[:-1]]
    k_right = np.r_[k[:-1], 0.0]
    masses = np.asarray(masses, dtype=float)
    omega_max = np.sqrt(np.max(2*(k_left + k_right)/masses))
    step = fraction/omega_max if np.isfinite(omega_max) and omega_max > 0 else np.inf
    if viscous_consts is not None:
        c = np.asarray(viscous_consts, dtype=float)
        rate_max = np.max(2*(np.r_[0.0, c[:-1]] + np.r_[c[:-1], 0.0])/masses)
        if np.isfinite(rate_max) and rate_max > 0:
            step = min(step, 2.5*fraction/rate_max)
    return step


@njit(cache=True)
def _delay_index(t, delays):
    """index of the last delay that is not larger than t, as helpers.finderb"""
    M = len(delays)
    if t <= delays[0]:
        return 0
    if t >= delays[M-1]:
        return M-1
    lo = 0
    hi = M-1
    while hi - lo > 1:
        mid = (lo + hi)//2
        if t < delays[mid]:
            hi = mid
        else:
            lo = mid
    return lo


@njit(cache=True)
def rhs(t, y, dydt, delays, heat_forces, damping, spring_consts, masses, viscous_consts):
    r"""rhs

    Right-hand side of the equations of motion of the linear chain, written
    into ``dydt``, see :func:`~udkm1Dsim.simulations.kernels.phonon_scipy.odefunc`:
    the acceleration of layer :math:`i` is the sum of the spring forces of
    its two neighbours with all orders of the inter-atomic potential, the
    damping force and the force of the thermal expansion of the current
    delay, divided by its mass.

    Args:
        t (float): time [s].
        y (ndarray[float]): shifts followed by velocities :math:`2L`.
        dydt (ndarray[float]): output, velocities followed by accelerations.
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion
            :math:`L \times M` [N].
        damping (ndarray[float]): phonon damping of the layers.
        spring_consts (ndarray[float]): spring constants :math:`L \times J`.
        masses (ndarray[float]): masses of the layers [kg].
        viscous_consts (ndarray[float]): viscous constants of the springs
            :math:`L` [kg/s].

    """
    L = len(masses)
    order = spring_consts.shape[1]
    m_idx = _delay_index(t, delays)
    for i in range(L):
        force = masses[i]*damping[i]*y[L+i] + heat_forces[i, m_idx]
        if i > 0:
            # viscosity of the spring between the left neighbour and this layer
            force -= viscous_consts[i-1]*(y[L+i] - y[L+i-1])
            # spring k_{i-1} between the left neighbour and this layer
            d = y[i] - y[i-1]
            power = d
            for j in range(order):
                force -= spring_consts[i-1, j]*power
                power *= d
        if i < L-1:
            # viscosity of the spring between this layer and the right neighbour
            force += viscous_consts[i]*(y[L+i+1] - y[L+i])
            # spring k_i between this layer and the right neighbour
            d = y[i+1] - y[i]
            power = d
            for j in range(order):
                force += spring_consts[i, j]*power
                power *= d
        dydt[i] = y[L+i]
        dydt[L+i] = force/masses[i]


@njit(cache=True)
def integrate_rk45(y, t0, t1, h, rtol, atol, max_step, delays, heat_forces, damping,
                   spring_consts, masses, viscous_consts):
    """integrate_rk45

    Advances the state ``y`` in place from ``t0`` to ``t1`` with the adaptive
    Dormand-Prince 5(4) scheme. The error control follows
    ``scipy.integrate.RK45``: the RMS norm of the local error, scaled by
    ``atol + rtol*|y|``, must stay below one.

    Args:
        y (ndarray[float]): state, advanced in place.
        t0 (float): start time.
        t1 (float): end time.
        h (float): initial step size, zero to estimate it.
        rtol (float): relative tolerance.
        atol (float): absolute tolerance.
        max_step (float): maximum step size.
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion.
        damping (ndarray[float]): phonon damping of the layers.
        spring_consts (ndarray[float]): spring constants.
        masses (ndarray[float]): masses of the layers.
        viscous_consts (ndarray[float]): viscous constants of the springs.

    Returns:
        h (float): step size the error control asks for next, to be reused
        for the next interval.

    """
    n = y.size
    k = np.empty((7, n))
    y_new = np.empty(n)
    t = t0
    span = t1 - t0
    if span <= 0.0:
        return h

    rhs(t, y, k[0], delays, heat_forces, damping, spring_consts, masses, viscous_consts)

    if h <= 0.0:
        # initial step size estimate as in scipy's select_initial_step
        d0 = 0.0
        d1 = 0.0
        for j in range(n):
            sc = atol + rtol*abs(y[j])
            d0 += (y[j]/sc)**2
            d1 += (k[0, j]/sc)**2
        d0 = np.sqrt(d0/n)
        d1 = np.sqrt(d1/n)
        if d0 < 1e-5 or d1 < 1e-5:
            h = 1e-6*span
        else:
            h = 0.01*d0/d1
        h = min(h, span)

    n_steps = 0
    while t < t1:
        # h is the step size the error control asks for, h_step the one that
        # is actually taken, clipped to max_step and to the end of the interval
        h_step = min(h, max_step)
        last = False
        if t + h_step >= t1:
            h_step = t1 - t
            last = True

        # stages 2..7
        for s in range(1, 7):
            for j in range(n):
                acc = 0.0
                for q in range(s):
                    acc += _A[s, q]*k[q, j]
                y_new[j] = y[j] + h_step*acc
            rhs(t + _C[s]*h_step, y_new, k[s], delays, heat_forces, damping, spring_consts,
                masses, viscous_consts)
        # y_new now holds the 5th order solution (stage 7 was evaluated at it)

        # error estimate
        err = 0.0
        for j in range(n):
            e = 0.0
            for q in range(7):
                e += _E[q]*k[q, j]
            e *= h_step
            sc = atol + rtol*max(abs(y[j]), abs(y_new[j]))
            err += (e/sc)**2
        err = np.sqrt(err/n)

        if err <= 1.0:
            # accept the step
            t = t1 if last else t + h_step
            for j in range(n):
                y[j] = y_new[j]
            # first-same-as-last: stage 7 is the derivative at the new point
            for j in range(n):
                k[0, j] = k[6, j]
            if err == 0.0:
                factor = 10.0
            else:
                factor = min(10.0, max(0.2, 0.9*err**(-0.2)))
            if h_step < h:
                # the step was clipped, keep the larger requested step size
                h = max(h, h_step*factor)
            else:
                h = h_step*factor
        else:
            factor = max(0.2, 0.9*err**(-0.2))
            h = h_step*factor

        n_steps += 1
        if n_steps > 10000000:
            raise RuntimeError('The adaptive integrator exceeded 1e7 steps in one interval!')
        if h < abs(span)*2.220446049250313e-16:
            raise RuntimeError('The adaptive integrator step size underflowed!')

    return h


@njit(cache=True)
def integrate_rk4(y, t0, t1, steps, delays, heat_forces, damping, spring_consts, masses,
                  viscous_consts):
    """integrate_rk4

    Advances the state ``y`` in place from ``t0`` to ``t1`` with the classical
    fixed-step Runge-Kutta scheme in ``steps`` sub-steps.

    Args:
        y (ndarray[float]): state, advanced in place.
        t0 (float): start time.
        t1 (float): end time.
        steps (int): number of sub-steps.
        delays (ndarray[float]): delays range of simulation [s].
        heat_forces (ndarray[float]): forces of the thermal expansion.
        damping (ndarray[float]): phonon damping of the layers.
        spring_consts (ndarray[float]): spring constants.
        masses (ndarray[float]): masses of the layers.
        viscous_consts (ndarray[float]): viscous constants of the springs.

    """
    n = y.size
    k1 = np.empty(n)
    k2 = np.empty(n)
    k3 = np.empty(n)
    k4 = np.empty(n)
    tmp = np.empty(n)
    h = (t1 - t0)/steps
    for step in range(steps):
        t = t0 + step*h
        rhs(t, y, k1, delays, heat_forces, damping, spring_consts, masses, viscous_consts)
        for j in range(n):
            tmp[j] = y[j] + 0.5*h*k1[j]
        rhs(t + 0.5*h, tmp, k2, delays, heat_forces, damping, spring_consts, masses,
            viscous_consts)
        for j in range(n):
            tmp[j] = y[j] + 0.5*h*k2[j]
        rhs(t + 0.5*h, tmp, k3, delays, heat_forces, damping, spring_consts, masses,
            viscous_consts)
        for j in range(n):
            tmp[j] = y[j] + h*k3[j]
        rhs(t + h, tmp, k4, delays, heat_forces, damping, spring_consts, masses,
            viscous_consts)
        for j in range(n):
            y[j] += h/6.0*(k1[j] + 2.0*k2[j] + 2.0*k3[j] + k4[j])
