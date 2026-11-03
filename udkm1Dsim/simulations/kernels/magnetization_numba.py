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

r"""Numba-accelerated kernel for the magnetization dynamics.

The kernel solves the same Landau-Lifshitz-Gilbert (LLG), inertial LLG (iLLG)
and Landau-Lifshitz-Bloch (LLB) equations as
:mod:`~udkm1Dsim.simulations.kernels.magnetization_scipy`, which documents the
physics, with the same :class:`~udkm1Dsim.simulations.kernels.magnetization_scipy.Inputs`
and :class:`~udkm1Dsim.simulations.kernels.magnetization_scipy.MagneticParameters`.
In contrast to the ``scipy`` backend not only the right-hand sides but also
the time integration run in ``numba``'s nopython mode: :func:`llg_rhs`,
:func:`illg_rhs` and :func:`llb_rhs` are plain loops over the magnetic layers
and their sublattices, assembled from the same per-term field functions as
the reference kernel, and the integrators are an adaptive Dormand-Prince 5(4)
Runge-Kutta scheme with the ``rtol`` and ``atol`` semantics of
``scipy.integrate.solve_ivp`` and a fixed-step classical Runge-Kutta scheme.
The integrators step exactly onto every requested delay, so no dense output is
needed. All compiled functions are cached on disk.

"""

__all__ = ['solve', 'rhs', 'llg_rhs', 'illg_rhs', 'llb_rhs', 'integrate_rk45', 'integrate_rk4']

__docformat__ = 'restructuredtext'

import numpy as np
from tqdm.auto import tqdm

from . import HAS_NUMBA
from .magnetization_scipy import GAMMA_E, MIN_MAG, MODELS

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


def solve(model, init_state, inputs, params, ode_options, backend_options=None,
          progress_bar=False):
    r"""solve

    Solves the magnetization dynamics of the given ``model`` for all magnetic
    layers and their sublattices with a ``numba``-compiled adaptive or
    fixed-step Runge-Kutta integrator. Same interface as
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.solve`.

    Args:
        model (str): one of ``llg``, ``illg`` or ``llb``.
        init_state (ndarray[float]): initial state - cartesian
            :math:`N \times P \times 3` magnetization for ``llg`` and ``llb``
            and :math:`2 \times N \times P \times 3` for ``illg`` holding the
            unit vectors and their velocities.
        inputs (Inputs): time-dependent inputs on the delay grid.
        params (MagneticParameters): material parameters of the magnetic
            layers.
        ode_options (dict): options of the scipy solve_ivp ode solver, of
            which ``rtol``, ``atol``, ``max_step`` and ``first_step`` are used
            by the adaptive integrator.
        backend_options (dict, optional): ``method`` is either ``rk45``
            (adaptive, default) or ``rk4`` (fixed step) and ``max_step`` the
            largest time step in seconds. For ``rk4`` a ``max_step`` of
            ``None`` takes one step per requested delay. Defaults to None.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.

    Returns:
        magnetization_map (ndarray[float]): cartesian spatio-temporal
        magnetization map :math:`M \times N \times P \times 3` of the magnetic
        layers.

    """
    if not HAS_NUMBA:
        raise RuntimeError('The numba backend requires the optional numba package!')

    options = {'method': 'rk45', 'max_step': None}
    options.update(backend_options or {})
    if options['method'] not in ('rk45', 'rk4'):
        raise ValueError('method of backend_options must be either \'rk45\' or \'rk4\'!')

    model_id = MODELS[model]
    delays = inputs.delays
    M = len(delays)
    N, P = params.active.shape
    y = np.ascontiguousarray(np.asarray(init_state, dtype=float).ravel().copy())
    result = np.empty((M, y.size))
    result[0] = y

    rtol = float(ode_options.get('rtol', 1e-3))
    atol = float(ode_options.get('atol', 1e-6))
    max_step = ode_options.get('max_step', np.inf)
    max_step = np.inf if max_step is None else float(max_step)
    if options['max_step'] is not None:
        max_step = min(max_step, float(options['max_step']))
    first_step = ode_options.get('first_step', None)
    h = 0.0 if first_step is None else float(first_step)

    pbar = tqdm(total=M-1) if progress_bar else None

    for m in range(1, M):
        t0, t1 = delays[m-1], delays[m]
        if options['method'] == 'rk4':
            span = t1 - t0
            steps = 1 if not np.isfinite(max_step) else max(1, int(np.ceil(abs(span)/max_step)))
            integrate_rk4(y, t0, t1, steps, model_id, inputs, params)
        else:
            h = integrate_rk45(y, t0, t1, h, rtol, atol, max_step, model_id, inputs, params)
        result[m] = y
        if pbar is not None:
            pbar.update(1)
            pbar.set_description(f'Delay = {t1*1e12:.3f} ps')

    if pbar is not None:
        pbar.close()

    if model == 'llb':
        magnetization_map = result.reshape([M, N, P, 3])
    else:
        # llg and illg: rescale the unit vectors by the given norm
        if model == 'illg':
            result = result.reshape([M, 2, N, P, 3])[:, 0]
        else:
            result = result.reshape([M, N, P, 3])
        norms = np.sqrt(np.sum(result**2, axis=3))
        norms[norms < MIN_MAG] = 1.0
        magnetization_map = result/norms[..., np.newaxis]*inputs.norm_map[..., np.newaxis]

    return np.ascontiguousarray(magnetization_map*params.active[np.newaxis, :, :, np.newaxis])


# interpolation of the inputs and the tables


@njit(cache=True)
def _time_weights(t, delays):
    """index of the lower grid point and weight of the upper one for a
    linear interpolation in time, holding the boundary values outside"""
    M = len(delays)
    if M < 2:
        return 0, 0.0
    lo = 0
    hi = M
    while hi - lo > 1:
        mid = (lo + hi)//2
        if t < delays[mid]:
            hi = mid
        else:
            lo = mid
    idx = min(lo, M-2)
    w = (t - delays[idx])/(delays[idx+1] - delays[idx])
    if w < 0.0:
        w = 0.0
    elif w > 1.0:
        w = 1.0
    return idx, w


@njit(cache=True)
def _interp_table(grid, row, T):
    """linear interpolation of a table row on an ascending temperature grid,
    holding the boundary values outside of the grid"""
    n = grid.size
    if n < 2 or T <= grid[0]:
        return row[0]
    if T >= grid[n-1]:
        return row[n-1]
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi)//2
        if T < grid[mid]:
            hi = mid
        else:
            lo = mid
    w = (T - grid[lo])/(grid[hi] - grid[lo])
    return (1.0 - w)*row[lo] + w*row[hi]


# effective field, term by term, for sublattice a of layer i


@njit(cache=True)
def _static_field(i, a, mx, my, mz, ref, hx, hy, hz, strain, m, params, N):
    """external field, easy-axis anisotropy field, magnetoelastic field and
    interlayer exchange field with the same sublattice of the neighbouring
    layers, see magnetization_scipy.effective_field"""
    Ms = params.mag_saturations[i, a]
    scale = max(ref, MIN_MAG)**(params.aniso_exponents[i, a] - 2)
    fac = 2.0/Ms*scale
    Bx = hx + fac*(params.anisotropies[i, a, 0]
                   - params.magnetoelastic_couplings[i, a, 0]*strain)*mx
    By = hy + fac*(params.anisotropies[i, a, 1]
                   - params.magnetoelastic_couplings[i, a, 1]*strain)*my
    Bz = hz + fac*(params.anisotropies[i, a, 2]
                   - params.magnetoelastic_couplings[i, a, 2]*strain)*mz
    es = 2.0/(Ms*params.thicknesses[i]**2)
    if i > 0:
        aa = es*params.exch_stiffnesses[i, 0]
        Bx += aa*(m[i-1, a, 0] - mx)
        By += aa*(m[i-1, a, 1] - my)
        Bz += aa*(m[i-1, a, 2] - mz)
    if i < N-1:
        aa = es*params.exch_stiffnesses[i, 1]
        Bx += aa*(m[i+1, a, 0] - mx)
        By += aa*(m[i+1, a, 1] - my)
        Bz += aa*(m[i+1, a, 2] - mz)
    return Bx, By, Bz


@njit(cache=True)
def _sublattice_exchange_field(i, a, m, m2, params, transverse):
    """mean-field exchange field of the other sublattices of the layer, the
    full field for the LLG (magnetization_scipy.sublattice_exchange_field) or
    its transverse part for the LLB
    (magnetization_scipy.transverse_sublattice_exchange_field)"""
    P = params.active.shape[1]
    mu = params.mag_moments[i, a] if params.mag_moments[i, a] > 0.0 else np.inf
    mx = m[i, a, 0]
    my = m[i, a, 1]
    mz = m[i, a, 2]
    Bx = 0.0
    By = 0.0
    Bz = 0.0
    for c in range(P):
        if c == a or params.active[i, c] == 0.0:
            continue
        Jac = params.mf_exch_couplings[i, a, c]/mu
        if Jac == 0.0:
            continue
        if transverse:
            dot = mx*m[i, c, 0] + my*m[i, c, 1] + mz*m[i, c, 2]
            Bx += Jac*(m[i, c, 0] - dot*mx/m2)
            By += Jac*(m[i, c, 1] - dot*my/m2)
            Bz += Jac*(m[i, c, 2] - dot*mz/m2)
        else:
            Bx += Jac*m[i, c, 0]
            By += Jac*m[i, c, 1]
            Bz += Jac*m[i, c, 2]
    return Bx, By, Bz


@njit(cache=True)
def _longitudinal_coefficient(i, a, m, norm, eq, params):
    """coefficient of the longitudinal field B_par = coef * m_a of the LLB,
    see magnetization_scipy.longitudinal_field; eq holds the interpolated
    equilibrium tables [m_e, alpha_par, alpha_perp, chi] of the layer"""
    P = params.active.shape[1]
    mu = params.mag_moments[i, a] if params.mag_moments[i, a] > 0.0 else np.inf
    chi_a = eq[a, 3]
    me_a = eq[a, 0]
    ms = max(norm, MIN_MAG)
    pref = 1.0/chi_a if chi_a != 0.0 else 0.0
    cross_term = 0.0
    for c in range(P):
        if c == a or params.active[i, c] == 0.0:
            continue
        Jabs = abs(params.mf_exch_couplings[i, a, c])/mu
        if chi_a != 0.0:
            pref += Jabs*eq[c, 3]/chi_a
        dot = m[i, a, 0]*m[i, c, 0] + m[i, a, 1]*m[i, c, 1] + m[i, a, 2]*m[i, c, 2]
        tau = abs(dot)/ms
        if me_a > 1e-6:
            cross_term += Jabs*(tau - eq[c, 0])/me_a
        else:
            cross_term += Jabs*tau/ms
    if me_a > 1e-6:
        return -pref*(norm - me_a)/me_a + cross_term
    return -pref + cross_term


@njit(cache=True)
def _exchange_relaxation_torque(i, eq, norms, B_par, params, dydt):
    """adds the exchange-relaxation torque between the two sublattices of
    layer i to dydt, see magnetization_scipy.exchange_relaxation_torque"""
    P = params.active.shape[1]
    rate = params.exch_relax_rates[i]
    if P != 2 or rate == 0.0 or params.active[i, 0] == 0.0 or params.active[i, 1] == 0.0:
        return
    mu0 = params.mag_moments[i, 0]
    mu1 = params.mag_moments[i, 1]
    m0 = max(norms[0], MIN_MAG)
    m1 = max(norms[1], MIN_MAG)
    num = params.concentrations[i, 0]*mu0*m0 + params.concentrations[i, 1]*mu1*m1
    den = max(mu0*m0*mu1*m1, 1e-300)
    base = abs(GAMMA_E)*rate*num/den
    ka = (i*P)*3
    kb = (i*P + 1)*3
    for c in range(3):
        D = mu0*B_par[0, c] - mu1*B_par[1, c]
        dydt[ka + c] += base*eq[0, 1]*D
        dydt[kb + c] -= base*eq[1, 1]*D


# right-hand sides


@njit(cache=True)
def _unit_vectors(y, inputs, idx, w, N, P):
    """unit vectors n, magnetizations m = norm(t) n and the interpolated
    norms of the LLG and iLLG state"""
    n = np.empty((N, P, 3))
    m = np.empty((N, P, 3))
    norms = np.empty((N, P))
    for i in range(N):
        for a in range(P):
            k = (i*P + a)*3
            length = np.sqrt(y[k]**2 + y[k+1]**2 + y[k+2]**2)
            if length < MIN_MAG:
                length = 1.0
            ref = (1.0 - w)*inputs.norm_map[idx, i, a] + w*inputs.norm_map[idx+1, i, a]
            norms[i, a] = ref
            for c in range(3):
                n[i, a, c] = y[k+c]/length
                m[i, a, c] = ref*n[i, a, c]
    return n, m, norms


@njit(cache=True)
def llg_rhs(t, y, dydt, inputs, params):
    """llg_rhs

    Right-hand side of the Landau-Lifshitz-Gilbert equation for the unit
    vectors of all sublattices of all magnetic layers, written into ``dydt``,
    see :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.llg_rhs`.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened unit vectors :math:`N \\times P \\times 3`.
        dydt (ndarray[float]): output, flattened temporal derivative.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

    """
    N, P = params.active.shape
    idx, w = _time_weights(t, inputs.delays)
    w0 = 1.0 - w
    hx = w0*inputs.H_ext[idx, 0] + w*inputs.H_ext[idx+1, 0]
    hy = w0*inputs.H_ext[idx, 1] + w*inputs.H_ext[idx+1, 1]
    hz = w0*inputs.H_ext[idx, 2] + w*inputs.H_ext[idx+1, 2]
    n, m, norms = _unit_vectors(y, inputs, idx, w, N, P)

    for i in range(N):
        strain = w0*inputs.strain_map[idx, i] + w*inputs.strain_map[idx+1, i]
        for a in range(P):
            k = (i*P + a)*3
            if params.active[i, a] == 0.0:
                dydt[k] = 0.0
                dydt[k+1] = 0.0
                dydt[k+2] = 0.0
                continue
            Bx, By, Bz = _static_field(i, a, m[i, a, 0], m[i, a, 1], m[i, a, 2], norms[i, a],
                                       hx, hy, hz, strain, m, params, N)
            ex, ey, ez = _sublattice_exchange_field(i, a, m, 1.0, params, False)
            Bx += ex
            By += ey
            Bz += ez
            nx = n[i, a, 0]
            ny = n[i, a, 1]
            nz = n[i, a, 2]
            # precession n x B and damping n x (n x B)
            px = ny*Bz - nz*By
            py = nz*Bx - nx*Bz
            pz = nx*By - ny*Bx
            dx = ny*pz - nz*py
            dy = nz*px - nx*pz
            dz = nx*py - ny*px
            alpha = params.gilbert_dampings[i, a]
            g = GAMMA_E/(1.0 + alpha**2)
            dydt[k] = g*(px + alpha*dx)
            dydt[k+1] = g*(py + alpha*dy)
            dydt[k+2] = g*(pz + alpha*dz)


@njit(cache=True)
def illg_rhs(t, y, dydt, inputs, params):
    """illg_rhs

    Right-hand side of the inertial Landau-Lifshitz-Gilbert equation for the
    unit vectors and their velocities, written into ``dydt``, see
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.illg_rhs`. The
    state holds all unit vectors followed by all velocities.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened unit vectors and velocities
            :math:`2 \\times N \\times P \\times 3`.
        dydt (ndarray[float]): output, flattened temporal derivative.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

    """
    N, P = params.active.shape
    idx, w = _time_weights(t, inputs.delays)
    w0 = 1.0 - w
    hx = w0*inputs.H_ext[idx, 0] + w*inputs.H_ext[idx+1, 0]
    hy = w0*inputs.H_ext[idx, 1] + w*inputs.H_ext[idx+1, 1]
    hz = w0*inputs.H_ext[idx, 2] + w*inputs.H_ext[idx+1, 2]
    n, m, norms = _unit_vectors(y, inputs, idx, w, N, P)
    offset = 3*N*P

    for i in range(N):
        strain = w0*inputs.strain_map[idx, i] + w*inputs.strain_map[idx+1, i]
        for a in range(P):
            k = (i*P + a)*3
            kv = offset + k
            if params.active[i, a] == 0.0:
                for c in range(3):
                    dydt[k+c] = 0.0
                    dydt[kv+c] = 0.0
                continue
            Bx, By, Bz = _static_field(i, a, m[i, a, 0], m[i, a, 1], m[i, a, 2], norms[i, a],
                                       hx, hy, hz, strain, m, params, N)
            ex, ey, ez = _sublattice_exchange_field(i, a, m, 1.0, params, False)
            Bx += ex
            By += ey
            Bz += ez
            nx = n[i, a, 0]
            ny = n[i, a, 1]
            nz = n[i, a, 2]
            vx = y[kv]
            vy = y[kv+1]
            vz = y[kv+2]
            # n x (n x B)
            px = ny*Bz - nz*By
            py = nz*Bx - nx*Bz
            pz = nx*By - ny*Bx
            dx = ny*pz - nz*py
            dy = nz*px - nx*pz
            dz = nx*py - ny*px
            # n x v
            cx = ny*vz - nz*vy
            cy = nz*vx - nx*vz
            cz = nx*vy - ny*vx
            v2 = vx*vx + vy*vy + vz*vz
            alpha = params.gilbert_dampings[i, a]
            inv = 1.0/(alpha*params.inertial_times[i, a])
            dydt[k] = vx
            dydt[k+1] = vy
            dydt[k+2] = vz
            dydt[kv] = inv*(GAMMA_E*dx - alpha*vx - cx) - nx*v2
            dydt[kv+1] = inv*(GAMMA_E*dy - alpha*vy - cy) - ny*v2
            dydt[kv+2] = inv*(GAMMA_E*dz - alpha*vz - cz) - nz*v2


@njit(cache=True)
def llb_rhs(t, y, dydt, inputs, params):
    """llb_rhs

    Right-hand side of the Landau-Lifshitz-Bloch equation for the
    magnetization vectors of all sublattices of all magnetic layers, written
    into ``dydt``, see
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.llb_rhs`.

    Args:
        t (float): time [s].
        y (ndarray[float]): flattened magnetization vectors
            :math:`N \\times P \\times 3`.
        dydt (ndarray[float]): output, flattened temporal derivative.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

    """
    N, P = params.active.shape
    idx, w = _time_weights(t, inputs.delays)
    w0 = 1.0 - w
    hx = w0*inputs.H_ext[idx, 0] + w*inputs.H_ext[idx+1, 0]
    hy = w0*inputs.H_ext[idx, 1] + w*inputs.H_ext[idx+1, 1]
    hz = w0*inputs.H_ext[idx, 2] + w*inputs.H_ext[idx+1, 2]
    m = np.empty((N, P, 3))
    for i in range(N):
        for a in range(P):
            k = (i*P + a)*3
            for c in range(3):
                m[i, a, c] = y[k+c]
    # per-layer scratch: interpolated tables, norms, full and longitudinal field
    eq = np.empty((P, 4))
    norms = np.empty(P)
    B = np.empty((P, 3))
    B_par = np.empty((P, 3))

    for i in range(N):
        T = w0*inputs.temp_map[idx, i] + w*inputs.temp_map[idx+1, i]
        strain = w0*inputs.strain_map[idx, i] + w*inputs.strain_map[idx+1, i]
        for a in range(P):
            for q in range(4):
                eq[a, q] = _interp_table(params.temp_grid, params.tables[i, a, q], T)
            norms[a] = np.sqrt(m[i, a, 0]**2 + m[i, a, 1]**2 + m[i, a, 2]**2)
        # fields of all sublattices first, the torque needs all longitudinal fields
        for a in range(P):
            if params.active[i, a] == 0.0:
                for c in range(3):
                    B[a, c] = 0.0
                    B_par[a, c] = 0.0
                continue
            m2 = max(norms[a], MIN_MAG)**2
            Bx, By, Bz = _static_field(i, a, m[i, a, 0], m[i, a, 1], m[i, a, 2], eq[a, 0],
                                       hx, hy, hz, strain, m, params, N)
            ex, ey, ez = _sublattice_exchange_field(i, a, m, m2, params, True)
            coef = _longitudinal_coefficient(i, a, m, norms[a], eq, params)
            B_par[a, 0] = coef*m[i, a, 0]
            B_par[a, 1] = coef*m[i, a, 1]
            B_par[a, 2] = coef*m[i, a, 2]
            B[a, 0] = Bx + ex + B_par[a, 0]
            B[a, 1] = By + ey + B_par[a, 1]
            B[a, 2] = Bz + ez + B_par[a, 2]
        # precession, transverse and longitudinal relaxation
        for a in range(P):
            k = (i*P + a)*3
            if params.active[i, a] == 0.0:
                dydt[k] = 0.0
                dydt[k+1] = 0.0
                dydt[k+2] = 0.0
                continue
            mx = m[i, a, 0]
            my = m[i, a, 1]
            mz = m[i, a, 2]
            rx = my*B[a, 2] - mz*B[a, 1]
            ry = mz*B[a, 0] - mx*B[a, 2]
            rz = mx*B[a, 1] - my*B[a, 0]
            tx = my*rz - mz*ry
            ty = mz*rx - mx*rz
            tz = mx*ry - my*rx
            mb = mx*B[a, 0] + my*B[a, 1] + mz*B[a, 2]
            m2 = max(norms[a], MIN_MAG)**2
            at = eq[a, 2]/m2
            al = eq[a, 1]/m2*mb
            dydt[k] = GAMMA_E*(rx + at*tx - al*mx)
            dydt[k+1] = GAMMA_E*(ry + at*ty - al*my)
            dydt[k+2] = GAMMA_E*(rz + at*tz - al*mz)
        _exchange_relaxation_torque(i, eq, norms, B_par, params, dydt)


@njit(cache=True)
def rhs(model_id, t, y, dydt, inputs, params):
    """rhs

    Dispatches to the right-hand side of the model: ``0`` LLG, ``1`` iLLG,
    ``2`` LLB, see ``magnetization_scipy.MODELS``.

    Args:
        model_id (int): id of the model.
        t (float): time [s].
        y (ndarray[float]): flattened state.
        dydt (ndarray[float]): output, flattened temporal derivative.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

    """
    if model_id == 0:
        llg_rhs(t, y, dydt, inputs, params)
    elif model_id == 1:
        illg_rhs(t, y, dydt, inputs, params)
    else:
        llb_rhs(t, y, dydt, inputs, params)


# integrators


@njit(cache=True)
def integrate_rk45(y, t0, t1, h, rtol, atol, max_step, model_id, inputs, params):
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
        model_id (int): id of the model.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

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

    rhs(model_id, t, y, k[0], inputs, params)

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
            rhs(model_id, t + _C[s]*h_step, y_new, k[s], inputs, params)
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
def integrate_rk4(y, t0, t1, steps, model_id, inputs, params):
    """integrate_rk4

    Advances the state ``y`` in place from ``t0`` to ``t1`` with the classical
    fixed-step Runge-Kutta scheme in ``steps`` sub-steps.

    Args:
        y (ndarray[float]): state, advanced in place.
        t0 (float): start time.
        t1 (float): end time.
        steps (int): number of sub-steps.
        model_id (int): id of the model.
        inputs (Inputs): time-dependent inputs.
        params (MagneticParameters): material parameters.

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
        rhs(model_id, t, y, k1, inputs, params)
        for j in range(n):
            tmp[j] = y[j] + 0.5*h*k1[j]
        rhs(model_id, t + 0.5*h, tmp, k2, inputs, params)
        for j in range(n):
            tmp[j] = y[j] + 0.5*h*k2[j]
        rhs(model_id, t + 0.5*h, tmp, k3, inputs, params)
        for j in range(n):
            tmp[j] = y[j] + h*k3[j]
        rhs(model_id, t + h, tmp, k4, inputs, params)
        for j in range(n):
            y[j] += h/6.0*(k1[j] + 2.0*k2[j] + 2.0*k3[j] + k4[j])
