#!/usr/bin/env python
# -*- coding: utf-8 -*-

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

"""

__all__ = ['solve', 'odefunc']

__docformat__ = 'restructuredtext'

from ...helpers import multi_gauss
import numpy as np
from scipy.integrate import solve_ivp
from tqdm.auto import tqdm


def solve(init_temp, distances, delays, delay_pump, pulse_width, fluence,
          therm_conds, therm_cond_vector, heat_capacities, sub_system_coupling,
          densities, indices, dAdz, boundary_conditions, ode_options,
          progress_bar=False):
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

    Returns:
        temp_map (ndarray[float]): spatio-temporal temperature map
        :math:`M \times N \times K` [K].

    """
    M = len(delays)
    N = np.size(init_temp, 0)
    K = np.size(init_temp, 1)
    d_distances = np.diff(distances)

    if progress_bar:  # with tqdm progressbar
        pbar = tqdm()
        pbar.set_description('Delay = {:.3f} ps'.format(delays[0]*1e12))
        state = [delays[0], abs(delays[-1]-delays[0])/100]
    else:  # without progressbar
        pbar = None
        state = None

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
              pbar, state),
        t_eval=delays,
        **ode_options)

    if pbar is not None:  # close tqdm progressbar if used
        pbar.close()

    return np.array(sol.y.T).reshape([M, N, K], order='F')


def odefunc(t, u, N, K, d_x_grid, thermal_conds, therm_cond_vector,
            heat_capacities, sub_system_coupling, densities, indices, dAdz,
            fluence, delay_pump, pulse_length, bc_top_type, bc_top_value,
            bc_bottom_type, bc_bottom_value, pbar, state):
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
            pbar.set_description('Delay = {:.3f} ps'.format(t*1e12))
            state[0] = t
        elif n < 0:
            state[0] = t

    # reshape input temperature
    u = np.array(u).reshape([N, K], order='F')
    # initialize arrays
    dudt = np.zeros([N, K])
    ks = np.zeros([N, K])
    cs = np.zeros([N, K])
    rhos = densities

    # calculate external source
    source = np.zeros([N, K])
    if np.any(fluence):
        source[:, 0] = \
            dAdz * multi_gauss(t, s=pulse_length, x0=delay_pump, A=fluence)

    # calculate temperature-dependent parameters
    for ii in range(N):
        idx = indices[ii]
        for iii in range(K):
            if therm_cond_vector[idx][iii]:
                # temperature argument is a vector
                ks[ii, iii] = thermal_conds[idx][iii](u[ii, :])
            else:
                # temperature argument is a scalar
                ks[ii, iii] = thermal_conds[idx][iii](u[ii, iii])

            cs[ii, iii] = heat_capacities[idx][iii](u[ii, iii])
            source[ii, iii] = source[ii, iii] + sub_system_coupling[idx][iii](u[ii, :])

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
        dudt[-1, :] = (ks[-1, :]*(u[-1, :] - u[-2, :])/d_x_grid[-1]**2
                       + source[-1, :])/cs[-1, :]/rhos[-1]

    # calculate derivative
    for ii in range(1, N-1):
        dudt[ii, :] = ((
             ks[ii+1, :]*(u[ii+1, :] - u[ii, :])/(d_x_grid[ii])
             - ks[ii, :]*(u[ii, :] - u[ii-1, :])/(d_x_grid[ii-1]))
            / ((d_x_grid[ii]+d_x_grid[ii-1])/2) + source[ii, :])/cs[ii, :]/rhos[ii]

    return np.reshape(dudt, K*N, order='F')
