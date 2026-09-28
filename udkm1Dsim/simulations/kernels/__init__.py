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


"""Computational kernels for the simulations.

This sub-package holds the backend-specific solvers that the simulation
classes dispatch to: the evaluation of the right-hand side and of the
temperature-dependent material parameters as well as the time integration.
The ``scipy`` kernels integrate with ``scipy.integrate.solve_ivp``, the
``numba`` kernels bring their own integrators in nopython mode. The
simulation classes only prepare the inputs and post-process the results.

The optional ``numba`` dependency is probed here and nowhere else in the
package. ``HAS_NUMBA`` is ``False`` if ``numba`` is not installed, in which
case only the ``scipy`` backend is available.

"""

__all__ = ['HAS_NUMBA']

__docformat__ = 'restructuredtext'

try:
    import numba  # noqa: F401
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False
