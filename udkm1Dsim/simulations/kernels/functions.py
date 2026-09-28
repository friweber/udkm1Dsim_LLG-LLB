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


__all__ = ['is_vector_property', 'compile_property']

__docformat__ = 'restructuredtext'

import numpy  # noqa: F401 - required in the namespace of the generated code
from sympy import IndexedBase, lambdify, symbols, sympify
from sympy.printing.numpy import NumPyPrinter

from . import HAS_NUMBA

if HAS_NUMBA:
    from numba import njit


def is_vector_property(raw_lambda_str):
    """is_vector_property

    Determines whether a material property depends on the temperature of
    several sub-systems, e.g. ``'lambda T: (396)*(T[0]/T[1])'``, or only on
    the temperature of its own sub-system, e.g. ``'lambda T: 0.0109*T'``.

    This is the very same check that ``Layer.check_input`` makes in order to
    decide between a scalar symbol and a ``symarray`` as argument: the
    ``[``-indexing of the sub-system temperatures survives the ``'['`` to
    ``'_'`` rewrite as an underscore.

    Args:
        raw_lambda_str (str): string representation of the material property.

    Returns:
        vector (boolean): true if the property depends on the temperature of
        several sub-systems.

    """
    return '_' in _strip_lambda(raw_lambda_str)


def compile_property(raw_lambda_str, k, use_numba=False):
    """compile_property

    Converts the string representation of a material property into a single
    ``sympy`` expression and further into a callable function, which is either
    compiled by ``numba`` or a plain compiled Python function.

    Scalar properties, which depend only on the temperature of their own
    sub-system, are lambdified by ``sympy``, which is already as fast as it
    gets for pure arithmetic. Vector properties, which depend on the
    temperatures of several sub-systems, are always source-generated, since
    the array-unpacking of ``sympy.lambdify`` is what costs time on this path.

    The returned function is called with a scalar temperature for scalar
    properties and with the :math:`K \\times 1` temperature vector of all
    sub-systems of a single spatial grid point for vector properties. Use
    ``is_vector_property`` to distinguish both cases.

    Note that both backends do not accept the same set of expressions. Without
    ``numba`` any expression that ``sympy`` can print is compiled, while
    ``numba`` additionally requires the result to be compilable in its nopython
    mode. A property that is rejected only by ``numba`` is therefore usually
    fixed by running the simulation with ``backend = 'scipy'`` rather than by
    rewriting the material property.

    Args:
        raw_lambda_str (str): string representation of the material property.
        k (int): number of sub-systems.
        use_numba (boolean, optional): compile the function with ``numba``.
            Defaults to False.

    The returned function carries the ``sympy`` expression it was built from as
    ``expression``, together with ``is_vector`` and ``num_sub_systems``.

    Returns:
        func (@lambda): compiled function of the material property.

    """
    if use_numba and not HAS_NUMBA:
        raise RuntimeError('use_numba=True requested but numba is not installed!')

    s = _strip_lambda(raw_lambda_str)
    vector = '_' in s
    expr = sympify(s)

    if not vector:
        # the property depends only on the temperature of its own sub-system
        func = lambdify(symbols('T'), expr, modules='numpy')
    else:
        # the property depends on the temperatures of several sub-systems, so
        # the sub-system symbols T_0, T_1, ... are replaced by an indexed
        # temperature vector T[0], T[1], ... and the source of the function is
        # generated directly in order to avoid the array-unpacking of lambdify
        T = IndexedBase('T')
        indexed = expr.subs({symbols(f'T_{i:d}'): T[i] for i in range(k)})
        func = _exec_function(f'    return {NumPyPrinter().doprint(indexed):s}\n')

    if use_numba:
        func = njit(func)

    # the expression is kept on the function, so that a backend which fuses all
    # properties of a sample structure into a single compiled right-hand side
    # can recover it without being handed the strings a second time
    func.expression = expr
    func.is_vector = vector
    func.num_sub_systems = k

    return func


def _strip_lambda(raw_lambda_str):
    """_strip_lambda

    Strips the ``lambda``-prefix from the string representation of a material
    property and rewrites the ``[``-indexing of the sub-system temperatures,
    in the same way as ``Layer.check_input`` does.

    Args:
        raw_lambda_str (str): string representation of the material property.

    Returns:
        s (str): body of the material property function.

    """
    s = raw_lambda_str.split(':')[1] if ':' in raw_lambda_str else raw_lambda_str
    return s.replace('[', '_').replace(']', '').strip()


def _exec_function(body):
    """_exec_function

    Compiles the source of a function of the temperature vector ``T`` and
    returns the according function object.

    Args:
        body (str): body of the function to compile.

    Returns:
        func (@lambda): compiled function.

    """
    source = 'def _compiled_property(T):\n' + body
    namespace = {'numpy': numpy}
    exec(compile(source, '<compiled_property>', 'exec'), namespace)
    func = namespace['_compiled_property']
    # make the source available for introspection, e.g. for numba
    func.__source__ = source
    return func
