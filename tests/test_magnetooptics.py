#!/usr/bin/env python

import numpy as np
import pytest

import udkm1Dsim as ud
from udkm1Dsim import PolarMOKE, u
from udkm1Dsim.simulations.magnetooptics import characteristic_reflection, circular_indices

N_TBFE2 = 2.75 + 2.90j
Q_TBFE2 = 0.006 - 0.011j
WAVELENGTH = 400e-9


def make_structure(*layers):
    S = ud.Structure('test')
    for layer, n in layers:
        S.add_sub_structure(layer, n)
    return S


def make_layer(id, N, Q=0.0, dN=0.0, thickness=2):
    return ud.AmorphousLayer(id, id, thickness=thickness*u.nm, density=9000*u.kg/u.m**3,
                             atom=ud.Atom('Fe'), opt_ref_index=N, voigt_constant=Q,
                             opt_ref_index_per_strain=dN)


def moke_of(S):
    return PolarMOKE(S, True, WAVELENGTH*u.m, disp_messages=False, save_data=False)


def test_voigt_constant_property():
    layer = make_layer('a', N_TBFE2, Q_TBFE2)
    assert layer.voigt_constant == Q_TBFE2
    assert make_layer('b', 1.5).voigt_constant == 0


def test_circular_indices():
    Np, Nm = circular_indices(N_TBFE2, Q_TBFE2, 1.0)
    eps = N_TBFE2**2
    assert np.isclose(Np**2, eps*(1 - Q_TBFE2))
    assert np.isclose(Nm**2, eps*(1 + Q_TBFE2))
    assert Np.imag > 0 and Nm.imag > 0
    Np, Nm = circular_indices(N_TBFE2, Q_TBFE2, 0.0)
    assert np.isclose(Np, N_TBFE2) and np.isclose(Nm, N_TBFE2)


def test_fresnel_and_thin_film():
    # bare substrate
    r = characteristic_reflection([[1.5]], [1e-9], WAVELENGTH)
    assert np.isclose(r[0], (1 - 1.5)/(1 + 1.5))
    # quarter-wave layer of n1 on n2: r = (n2 - n1^2)/(n2 + n1^2)
    n1, n2 = 1.38, 1.9
    r = characteristic_reflection([[n1, n2]], [WAVELENGTH/(4*n1), 1e-9], WAVELENGTH)
    assert np.isclose(r[0], (n2 - n1**2)/(n2 + n1**2))
    # half-wave layer is absent
    r = characteristic_reflection([[n1, n2]], [WAVELENGTH/(2*n1), 1e-9], WAVELENGTH)
    assert np.isclose(r[0], (1 - n2)/(1 + n2))


def test_bulk_kerr_effect():
    """a thick magnetic film gives the Kerr angle of a semi-infinite medium
    Phi = -eps_xy/((eps_xx - 1) sqrt(eps_xx))"""
    S = make_structure((make_layer('m', N_TBFE2, Q_TBFE2), 200))
    sig = moke_of(S).calc_signals(mag_z=np.ones((1, 200)))
    eps = N_TBFE2**2
    eps_xy = 1j*eps*Q_TBFE2
    # the analytic expression is first order in Q
    assert np.isclose(sig['kerr'][0], -eps_xy/((eps - 1)*np.sqrt(eps)), rtol=1e-3)
    assert np.isclose(sig['r'][0], (1 - N_TBFE2)/(1 + N_TBFE2), rtol=1e-8)
    assert np.isclose(sig['R'][0], abs((1 - N_TBFE2)/(1 + N_TBFE2))**2, rtol=1e-3)
    # reversing the magnetization reverses the Kerr angle
    sig_r = moke_of(S).calc_signals(mag_z=-np.ones((1, 200)))
    assert np.isclose(sig_r['kerr'][0], -sig['kerr'][0], rtol=1e-6)
    # no magnetization, no Kerr effect
    sig_0 = moke_of(S).calc_signals(mag_z=np.zeros((1, 200)))
    assert sig_0['kerr'][0] == 0


def test_depth_sensitivity():
    """the Kerr angle is linear in the magnetization profile for small Q; its
    sensitivity decays with lambda/(4 pi k) and rotates its phase with
    4 pi n dz/lambda, so rotation and ellipticity weight the depth differently"""
    L = 100
    S = make_structure((make_layer('m', N_TBFE2, Q_TBFE2), L))
    moke = moke_of(S)
    sens = moke.sensitivity()
    profile = np.exp(-np.arange(L)/7.0)*np.cos(np.arange(L)/5.0)
    total = moke.calc_signals(mag_z=profile[np.newaxis])['kerr'][0]
    assert np.isclose(total, np.sum(sens*profile), rtol=1e-2)
    ratio = sens[1:30]/sens[0:29]
    dz = 2e-9
    assert np.allclose(np.abs(ratio), np.exp(-4*np.pi*N_TBFE2.imag*dz/WAVELENGTH), rtol=1e-2)
    assert np.allclose(np.angle(ratio), 4*np.pi*N_TBFE2.real*dz/WAVELENGTH, atol=1e-2)


def test_strain_changes_reflectivity():
    """a strained transparent film shifts the interference of its reflection"""
    film = make_layer('f', 1.5, dN=0.0, thickness=10)
    sub = make_layer('s', 3.5 + 0.01j, thickness=10)
    S = make_structure((film, 10), (sub, 1))
    moke = moke_of(S)
    strain = np.zeros((2, 11))
    strain[1, :10] = 1e-2
    sig = moke.calc_signals(mag_z=np.zeros((2, 11)), strain_map=strain)
    d = 100e-9*np.r_[1, 1.01]
    r = characteristic_reflection(np.array([[1.5, 3.5 + 0.01j]]*2), np.c_[d, [1e-9, 1e-9]],
                                  WAVELENGTH)
    assert np.allclose(sig['r'], r)
    assert abs(sig['R'][1] - sig['R'][0]) > 1e-3
    with pytest.raises(ValueError):
        moke.calc_signals()
