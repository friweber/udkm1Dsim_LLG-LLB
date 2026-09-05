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


"""Numba-accelerated right-hand side for the N-temperature heat diffusion
model.

Not implemented yet - this is filled in separately. This file defines the
contract that ``Heat.calc_heat_diffusion`` dispatches to for
``backend = 'numba'``, so that the real implementation can be dropped in
later without changing anything in ``heat.py``.

The real kernel has to fulfil the following contract:

* ``solve`` has the very same signature and return shape as
  ``kernels.heat_scipy.solve``, including the units of all arguments and of
  the returned temperature map.
* The material property functions are handed in already compiled by
  ``kernels.functions.compile_property`` with ``use_numba=True``, i.e. they
  are ``numba`` dispatchers. Scalar properties are called with a scalar
  temperature, vector properties with the :math:`K \\times 1` temperature
  vector of all sub-systems of a single spatial grid point. Which of both
  applies to the thermal conductivity is given by ``therm_cond_vector``.
* The time integration stays ``scipy.integrate.solve_ivp`` with the options
  from ``ode_options`` - only the evaluation of the right-hand side differs
  from the ``scipy`` backend.
* The material properties are evaluated by calling those compiled functions.
  They are deliberately *not* sampled onto lookup tables: a table costs memory
  that grows with the number of sub-systems and it only reproduces the
  expressions it was built for, whereas the single ``sympy`` expression per
  property stays the one source of truth and supports whatever a user writes
  in a material file.

Note that ``numba`` does not accept a list of dispatchers as an argument of a
nopython function, which is the reason why passing the compiled properties
into the kernel is not as straightforward as it looks. The route that keeps
the expressions as the source of truth is to source-generate *one* fused
right-hand side per sample structure - the per-cell property evaluation
written out from the ``sympy`` expressions and compiled as a whole, in the
same way as ``kernels.functions.compile_property`` already generates the
source of a single vector property - instead of handing individual function
objects to a compiled kernel.

"""

__all__ = ['solve']

__docformat__ = 'restructuredtext'


def solve(init_temp, distances, delays, delay_pump, pulse_width, fluence,
          therm_conds, therm_cond_vector, heat_capacities, sub_system_coupling,
          densities, indices, dAdz, boundary_conditions, ode_options,
          progress_bar=False):
    r"""solve

    Solves the 1D heat diffusion equation for :math:`K` sub-systems on the
    given spatial grid with a ``numba``-compiled right-hand side.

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
    raise NotImplementedError(
        'backend=\'numba\' RHS not implemented yet; use backend=\'scipy\'')
