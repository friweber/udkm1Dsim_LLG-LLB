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


"""Scipy-based right-hand side for the N-temperature heat diffusion model.

This is the reference implementation of the heat diffusion kernel and the
default backend of the :class:`Heat` simulation. The time integration is done
by ``scipy.integrate.solve_ivp`` with the method-of-lines, the temperature-
dependent material parameters are evaluated by plain compiled Python
functions.

The material parameters are evaluated once per distinct layer on the array of
all grid points of that layer instead of once per grid point, and the implicit
solvers are handed the sparsity pattern of the Jacobian - tridiagonal within a
sub-system plus the coupling of all sub-systems of a node - so that its
finite-difference approximation costs a number of right-hand side evaluations
that scales with the number of sub-systems instead of with the number of
unknowns.

"""

__all__ = ['solve', 'odefunc', 'group_grid_points', 'jacobian_sparsity']

__docformat__ = 'restructuredtext'

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix, diags, identity, kron
from tqdm.auto import tqdm

from ...helpers import multi_gauss

# solvers of solve_ivp that make use of a Jacobian sparsity pattern
_IMPLICIT_METHODS = ('Radau', 'BDF')


def solve(init_temp, distances, delays, delay_pump, pulse_width, fluence,
          therm_conds, therm_cond_vector, heat_capacities, sub_system_coupling,
          densities, indices, dAdz, boundary_conditions, ode_options,
          progress_bar=False, backend_options=None):
    r"""solve

    Solves the 1D heat diffusion equation for :math:`K` sub-systems on the
    given spatial grid by the method-of-lines using
    ``scipy.integrate.solve_ivp``.

    All temperature-independent quantities are prepared by
    ``Heat.calc_heat_diffusion``, which dispatches to this function for
    ``backend = 'scipy'``.

    Args:
        init_temp (ndarray[float]): initial spatial temperature profile on the
            spatial grid :math:`N \times K` [K].
        distances (ndarray[float]): spatial grid for calculation [m].
        delays (ndarray[float]): delays range of simulation [s].
        delay_pump (ndarray[float]): delays of the excitations [s].
        pulse_width (ndarray[float]): pulse widths of the excitations [s].
        fluence (ndarray[float]): excitation fluences [J/m²].
        therm_conds (list[list[@lambda]]): T-dependent thermal conductivity
            functions per layer and sub-system.
        therm_cond_vector (list[list[boolean]]): true if the according thermal
            conductivity function must be called with the temperature vector
            of all sub-systems instead of a scalar temperature.
        heat_capacities (list[list[@lambda]]): T-dependent heat capacity
            functions per layer and sub-system.
        sub_system_coupling (list[list[@lambda]]): T-dependent sub-system
            coupling functions per layer and sub-system.
        densities (ndarray[float]): density of the layers on the spatial grid
            [kg/m³].
        indices (ndarray[int]): indices of actual layers in respect to
            interpolated spatial grid.
        dAdz (ndarray[float]): differential absorption profile.
        boundary_conditions (dict{str, int, ndarray[float]}): boundary
            conditions of the top and bottom boundary.
        ode_options (dict): options for scipy solve_ivp ode solver.
        progress_bar (boolean, optional): enable tqdm progress bar. Defaults
            to False.
        backend_options (dict, optional): options of the kernel, unused by
            this one, which is configured through ``ode_options``. Defaults to
            None.

    Returns:
        temp_map (ndarray[float]): spatio-temporal temperature map
        :math:`M \times N \times K` [K].

    """
    M = len(delays)
    N = np.size(init_temp, 0)
    K = np.size(init_temp, 1)
    d_distances = np.diff(distances)
    groups = group_grid_points(indices)

    if progress_bar:  # with tqdm progressbar
        pbar = tqdm()
        pbar.set_description(f'Delay = {delays[0]*1e12:.3f} ps')
        state = [delays[0], abs(delays[-1]-delays[0])/100]
    else:  # without progressbar
        pbar = None
        state = None

    options = dict(ode_options)
    # the interval of an excitation may start where the source term is still
    # zero - an adaptive solver then chooses a large first step and can step
    # over the whole pump pulse, so the pulses are resolved with ten steps
    widths = np.atleast_1d(np.asarray(pulse_width, dtype=float))
    widths = widths[(np.atleast_1d(np.asarray(fluence, dtype=float)) != 0) & (widths > 0)]
    if widths.size > 0:
        max_step = options.get('max_step', np.inf)
        max_step = np.inf if max_step is None else max_step
        options['max_step'] = min(max_step, np.min(widths)/10)
    if options.get('method', 'RK45') in _IMPLICIT_METHODS \
            and 'jac' not in options and 'jac_sparsity' not in options:
        options['jac'] = finite_difference_jacobian(N, K)

    # solve pdepe with method-of-lines
    sol = solve_ivp(
        odefunc,
        [delays[0], delays[-1]],
        np.reshape(init_temp, K*N, order='F'),
        args=(N,
              K,
              d_distances,
              therm_conds,
              therm_cond_vector,
              heat_capacities,
              sub_system_coupling,
              densities,
              indices,
              dAdz,
              fluence,
              delay_pump,
              pulse_width,
              boundary_conditions['top_type'],
              boundary_conditions['top_value'],
              boundary_conditions['bottom_type'],
              boundary_conditions['bottom_value'],
              pbar, state, groups),
        t_eval=delays,
        **options)

    if pbar is not None:  # close tqdm progressbar if used
        pbar.close()

    return np.array(sol.y.T).reshape([M, N, K], order='F')


def group_grid_points(indices):
    """group_grid_points

    Groups the spatial grid points by the layer they belong to, so that the
    material parameters of a layer can be evaluated for all of its grid points
    at once.

    Args:
        indices (ndarray[int]): indices of actual layers in respect to
            interpolated spatial grid.

    Returns:
        groups (list[tuple]): list of ``(layer index, grid point indices)``.

    """
    indices = np.asarray(indices, dtype=int)
    return [(int(idx), np.flatnonzero(indices == idx)) for idx in np.unique(indices)]


def jacobian_sparsity(N, K):
    r"""jacobian_sparsity

    Sparsity pattern of the Jacobian of :func:`odefunc` for :math:`N` grid
    points and :math:`K` sub-systems. The temperature of a node depends on
    its own and its neighbours' temperatures of the same sub-system through
    the diffusion and on all sub-system temperatures of the node through the
    coupling. The unknowns are ordered node-first per sub-system, as in the
    column-major flattening of the :math:`N \times K` temperature array.

    Args:
        N (int): number of spatial grid points.
        K (int): number of sub-systems.

    Returns:
        sparsity (scipy.sparse.spmatrix): sparsity pattern.

    """
    if N > 1:
        tridiagonal = diags([np.ones(N-1), np.ones(N), np.ones(N-1)], [-1, 0, 1],
                            shape=(N, N))
    else:
        tridiagonal = identity(1)
    return (kron(identity(K), tridiagonal) + kron(np.ones((K, K)), identity(N))).tocsc()


def finite_difference_jacobian(N, K):
    r"""finite_difference_jacobian

    Returns the Jacobian of :func:`odefunc` for the implicit solvers of
    ``solve_ivp``, calculated by forward differences on the
    :func:`jacobian_sparsity` pattern. The columns of the grid points
    :math:`i \equiv c \bmod 3` of one sub-system never share a row, so the
    whole Jacobian costs :math:`3K + 1` evaluations of :func:`odefunc`.

    This replaces the internal finite differences of ``solve_ivp``, whose step
    factor grows without bound for columns that are exactly zero - e.g. a
    dummy sub-system without coupling and conduction - until it overflows and
    the solver fails with a singular matrix.

    Args:
        N (int): number of spatial grid points.
        K (int): number of sub-systems.

    Returns:
        jac (@lambda): Jacobian ``jac(t, u, *args)`` as sparse matrix, with
        the arguments of :func:`odefunc`.

    """
    pattern = jacobian_sparsity(N, K).tocoo()
    rows, cols = pattern.row, pattern.col
    nodes = np.arange(N*K) % N
    colors = (nodes % 3)*K + np.arange(N*K)//N
    members = [np.flatnonzero(colors == c) for c in range(3*K)]

    def jac(t, u, *args):
        f0 = odefunc(t, u, *args)
        h = np.sqrt(np.finfo(float).eps)*np.maximum(np.abs(u), 1.0)
        df = np.empty((N*K, 3*K))
        for c, sel in enumerate(members):
            if sel.size == 0:
                df[:, c] = 0
                continue
            v = u.copy()
            v[sel] += h[sel]
            # the exactly representable step
            h[sel] = v[sel] - u[sel]
            df[:, c] = odefunc(t, v, *args) - f0
        values = df[rows, colors[cols]]/h[cols]
        return csc_matrix((values, (rows, cols)), shape=(N*K, N*K))

    return jac


def odefunc(t, u, N, K, d_x_grid, thermal_conds, therm_cond_vector,
            heat_capacities, sub_system_coupling, densities, indices, dAdz,
            fluence, delay_pump, pulse_length, bc_top_type, bc_top_value,
            bc_bottom_type, bc_bottom_value, pbar, state, groups=None):
    """odefunc

    Ordinary differential equation that is solved for 1D heat diffusion.

    Args:
        t (ndarray[float]): internal time steps of the ode solver.
        u (ndarray[float]): internal variable of the ode solver.
        N (int): number of spatial grid points.
        K (int): number of sub-systems.
        d_x_grid (ndarray[float]): derivative of spatial grid.
        thermal_conds (list[list[@lambda]]): T-dependent thermal conductivity
            function handles.
        therm_cond_vector (list[list[boolean]]): true if the according thermal
            conductivity function must be called with the temperature vector
            of all sub-systems instead of a scalar temperature. This is known
            from the string representation of the property and is therefore
            determined only once, when the property list is assembled.
        heat_capacities (list[list[@lambda]]): T-dependent heat capacity
            function handles.
        sub_system_coupling (list[list[@lambda]]): T-dependent sub-system
            coupling.
        densities (ndarray[float]): density of layers.
        indices (ndarray[int]): indices of actual layers in respect to
            interpolated spatial grid.
        dAdz (ndarray[float]): differential absorption profile.
        fluence (ndarray[float]): excitation fluences.
        delay_pump (ndarray[float]): delay of excitations.
        pulse_length (ndarray[float]): pulse widths of excitations.
        bc_top_type (int): top boundary type.
        bc_top_value (ndarray[float]): top boundary value.
        bc_bottom_type (int): bottom boundary type.
        bc_bottom_value (ndarray[float]): bottom boundary value.
        pbar (tqdm): tqdm progressbar.
        state (list[float]): state variables for progress bar.
        groups (list[tuple], optional): grid points grouped by layer as
            returned by :func:`group_grid_points`. Defaults to None, in which
            case the grouping is determined on every call.

    Returns:
        dudt (ndarray[float]): temporal derivative of internal variable.

    """
    # state is a list containing last updated time t:
    # state = [last_t, dt]
    # I used a list because its values can be carried between function
    # calls throughout the ODE integration
    if pbar is not None:
        # set everything for the tqdm progressbar
        last_t, dt = state
        try:
            n = int((float(np.asarray(t).item()) - last_t)/dt)
        except ValueError:
            n = 0

        if n >= 1:
            pbar.update(n)
            pbar.set_description(f'Delay = {t*1e12:.3f} ps')
            state[0] = t
        elif n < 0:
            state[0] = t

    if groups is None:
        groups = group_grid_points(indices)

    # reshape input temperature
    u = np.array(u, dtype=float).reshape([N, K], order='F')
    # initialize arrays
    dudt = np.zeros([N, K])
    ks = np.empty([N, K])
    cs = np.empty([N, K])
    rhos = np.asarray(densities, dtype=float)[:, np.newaxis]

    # calculate external source
    source = np.zeros([N, K])
    if np.any(fluence):
        source[:, 0] = \
            dAdz * multi_gauss(t, s=pulse_length, x0=delay_pump, A=fluence)

    # calculate temperature-dependent parameters once per layer for all of
    # its grid points - the compiled properties are numpy-vectorized, vector
    # properties index the sub-systems along the first axis
    for idx, sel in groups:
        T_sel = u[sel, :]
        T_vec = T_sel.T
        for iii in range(K):
            if therm_cond_vector[idx][iii]:
                # temperature argument is a vector
                _assign(ks, sel, iii, thermal_conds[idx][iii](T_vec))
            else:
                # temperature argument is a scalar
                _assign(ks, sel, iii, thermal_conds[idx][iii](T_sel[:, iii]))

            _assign(cs, sel, iii, heat_capacities[idx][iii](T_sel[:, iii]))
            source[sel, iii] += np.broadcast_to(
                np.asarray(sub_system_coupling[idx][iii](T_vec), dtype=float).reshape(-1),
                (len(sel),))

    # boundary conditions
    if bc_top_type == 1:  # temperature
        u[0, :] = bc_top_value
    elif bc_top_type == 2:  # flux
        dudt[0, :] = ((ks[0, :]*(u[1, :] - u[0, :])/d_x_grid[0]
                       + bc_top_value)/d_x_grid[0]
                      + source[0, :])/cs[0, :]/rhos[0]
    else:  # isolator
        dudt[0, :] = (ks[0, :]*(u[1, :] - u[0, :])/d_x_grid[0]**2
                      + source[0, :])/cs[0, :]/rhos[0]

    if bc_bottom_type == 1:  # temperature
        u[-1, :] = bc_bottom_value
    elif bc_bottom_type == 2:  # flux
        dudt[-1, :] = ((bc_bottom_value
                        - ks[-1, :]*(u[-1, :] - u[-2, :])/d_x_grid[-1])/d_x_grid[-1]
                       + source[-1, :])/cs[-1, :]/rhos[-1]
    else:  # isolator
        dudt[-1, :] = (ks[-1, :]*(u[-2, :] - u[-1, :])/d_x_grid[-1]**2
                       + source[-1, :])/cs[-1, :]/rhos[-1]

    # calculate derivative of the interior nodes
    d_lower = d_x_grid[:-1, np.newaxis]
    d_upper = d_x_grid[1:, np.newaxis]
    dudt[1:-1, :] = ((
         ks[2:, :]*(u[2:, :] - u[1:-1, :])/d_upper
         - ks[1:-1, :]*(u[1:-1, :] - u[:-2, :])/d_lower)
        / ((d_upper+d_lower)/2) + source[1:-1, :])/cs[1:-1, :]/rhos[1:-1]

    return np.reshape(dudt, K*N, order='F')


def _assign(target, sel, iii, value):
    """_assign

    Assigns the result of a material property, which is either a scalar for
    a constant property or an array over the grid points, to the according
    grid points of a sub-system.

    Args:
        target (ndarray[float]): array to assign to.
        sel (ndarray[int]): grid point indices.
        iii (int): sub-system index.
        value (float, ndarray[float]): value(s) of the property.

    """
    value = np.asarray(value, dtype=float)
    if value.ndim == 0:
        target[sel, iii] = value
    else:
        target[sel, iii] = value.reshape(-1)
