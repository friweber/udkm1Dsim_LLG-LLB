#!/usr/bin/env python
# -*- coding: utf-8 -*-

from udkm1Dsim.simulations.kernels import HAS_NUMBA, functions, heat_numba, heat_scipy
from udkm1Dsim.simulations.kernels.functions import compile_property, is_vector_property
import inspect
import numpy as np
import pytest
from sympy import lambdify, symarray, symbols, sympify


# scalar and vector material properties as they appear in material files

scalar_properties = ['lambda T: 0.0109*T',
                     '0.112*T',
                     '455.2 + 0.112*T - 2.1935e6/T**2',
                     '10.0',
                     '0.0',
                     '4e4*(1+24.9/(1+abs((T-500.0)/5.0)**0.7))',
                     ]

vector_properties = ['lambda T: (396)*(T[0]/T[1])',
                     'lambda T: 5e17*(T[1]-T[0])',
                     '5e17*(T_1-T_0)',
                     '-1.9e18*(T_0-T_1)-2.4e17*(T_0-T_2)',
                     ]

temperatures = np.r_[50.0:1500.0:37.0]


def reference(raw_lambda_str, k):
    """function handle of a material property as created by Layer.check_input"""
    s = raw_lambda_str.split(':')[1] if ':' in raw_lambda_str else raw_lambda_str
    s = s.replace('[', '_').replace(']', '').strip()
    if '_' in s:
        return lambdify([symarray('T', k)], sympify(s), modules='numpy')
    return lambdify(symbols('T'), sympify(s), modules='numpy')


# tests


@pytest.mark.parametrize('raw', scalar_properties)
def test_is_vector_property_scalar(raw):
    assert not is_vector_property(raw)


@pytest.mark.parametrize('raw', vector_properties)
def test_is_vector_property_vector(raw):
    assert is_vector_property(raw)


@pytest.mark.parametrize('raw', scalar_properties)
def test_compile_property_scalar(raw):
    func = compile_property(raw, 3)
    ref = reference(raw, 3)
    for T in temperatures:
        assert func(T) == ref(T)


@pytest.mark.parametrize('raw', vector_properties)
def test_compile_property_vector(raw):
    func = compile_property(raw, 3)
    ref = reference(raw, 3)
    for T in temperatures:
        temps = np.r_[T, 1.3*T, 0.7*T]
        assert func(temps) == ref(temps)


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
@pytest.mark.parametrize('raw', [scalar_properties[2], vector_properties[2]])
def test_compile_property_numba(raw):
    func = compile_property(raw, 3, use_numba=True)
    ref = compile_property(raw, 3, use_numba=False)
    temps = np.r_[300.0, 390.0, 210.0]
    if is_vector_property(raw):
        assert func(temps) == ref(temps)
    else:
        assert func(temps[0]) == ref(temps[0])


def test_compile_property_without_numba(monkeypatch):
    """requesting numba without numba being installed must fail clearly"""
    monkeypatch.setattr(functions, 'HAS_NUMBA', False)
    with pytest.raises(RuntimeError):
        compile_property('0.112*T', 1, use_numba=True)


def test_heat_numba_solve_not_implemented():
    """the numba kernel is not implemented yet, but the stub must define the
    contract and fail with a clear NotImplementedError"""
    with pytest.raises(NotImplementedError):
        heat_numba.solve(*(None,)*15)


def test_solve_signatures_match():
    """all backends must be interchangeable for Heat.calc_heat_diffusion"""
    assert inspect.signature(heat_numba.solve) == inspect.signature(heat_scipy.solve)
