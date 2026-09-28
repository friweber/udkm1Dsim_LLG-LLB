#!/usr/bin/env python

import inspect

import numpy as np
import pytest
from scipy.optimize import fsolve
from sympy import lambdify, symarray, symbols, sympify

from udkm1Dsim.simulations.kernels import (
    HAS_NUMBA,
    functions,
    heat_numba,
    heat_scipy,
    magnetization_numba,
    magnetization_scipy,
    mean_field,
    phonon_numba,
    phonon_scipy,
)
from udkm1Dsim.simulations.kernels.functions import compile_property, is_vector_property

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


@pytest.mark.skipif(HAS_NUMBA, reason='numba is installed')
def test_heat_numba_solve_without_numba():
    """without numba the kernel must fail with a clear message"""
    with pytest.raises(RuntimeError):
        heat_numba.solve(*(None,)*15)


def test_solve_signatures_match():
    """all backends must be interchangeable for Heat.calc_heat_diffusion"""
    assert inspect.signature(heat_numba.solve) == inspect.signature(heat_scipy.solve)


def test_magnetization_solve_signatures_match():
    """all backends must be interchangeable for Magnetization.solve"""
    assert inspect.signature(magnetization_numba.solve) \
        == inspect.signature(magnetization_scipy.solve)


def test_phonon_solve_signatures_match():
    """all backends must be interchangeable for PhononNum.calc_strain_map"""
    assert inspect.signature(phonon_numba.solve) == inspect.signature(phonon_scipy.solve)


@pytest.mark.skipif(HAS_NUMBA, reason='numba is installed')
def test_phonon_numba_solve_without_numba():
    """without numba the kernel must fail with a clear message"""
    with pytest.raises(RuntimeError):
        phonon_numba.solve(*(None,)*7)


def test_phonon_forces():
    """the spring force of a harmonic chain, its anharmonic orders and the
    stick force of the thermal expansion"""
    k = np.array([[2.0], [3.0], [5.0]])
    x = np.array([0.0, 1.0, 3.0])
    F = phonon_scipy.force_from_spring(np.r_[np.diff(x), 0], np.r_[0, np.diff(x)], k)
    # F_0 = k_0 (x_1 - x_0), F_1 = -k_0 (x_1 - x_0) + k_1 (x_2 - x_1), F_2 = -k_1 (x_2 - x_1)
    assert np.allclose(F, [2.0, -2.0 + 6.0, -6.0])
    # a quadratic order adds k^2 d^2 with the sign of the linear term
    k2 = np.array([[2.0, 0.5], [3.0, 0.5], [5.0, 0.5]])
    F2 = phonon_scipy.force_from_spring(np.r_[np.diff(x), 0], np.r_[0, np.diff(x)], k2)
    assert np.allclose(F2, F + [0.5, -0.5 + 2.0, -2.0])
    # sticks act like negative displacements of the springs
    sticks = np.array([[1.0, 2.0, 0.0]])
    F_heat = phonon_scipy.force_from_heat(sticks, k)
    assert F_heat.shape == (3, 1)
    assert np.allclose(F_heat[:, 0], [-2.0, 2.0 - 6.0, 6.0])
    assert np.allclose(phonon_scipy.force_from_damping(np.r_[1.0, 2.0, 3.0], np.r_[0.1, 0.1, 0.1],
                                                       np.r_[1.0, 1.0, 1.0]), [0.1, 0.2, 0.3])


@pytest.mark.skipif(HAS_NUMBA, reason='numba is installed')
def test_magnetization_numba_solve_without_numba():
    """without numba the kernel must fail with a clear message"""
    with pytest.raises(RuntimeError):
        magnetization_numba.solve(*(None,)*5)


def test_heat_scipy_vectorized_rhs_matches_pointwise():
    """the per-layer evaluation of the material properties must give the same
    right-hand side as a per-point evaluation"""
    rng = np.random.default_rng(0)
    N, K = 12, 2
    indices = np.r_[[0]*5, [1]*7]
    u = 300 + 100*rng.random((N, K))
    thermal_conds = [[lambda T: 0.01*T, lambda T: 5.0], [lambda T: 20.0, lambda T: 0.1*T]]
    therm_cond_vector = [[False, False], [False, False]]
    heat_capacities = [[lambda T: 0.1*T, lambda T: 500.0], [lambda T: 100.0, lambda T: 600.0]]
    sub_system_coupling = [[lambda T: -1e18*(T[0]-T[1]), lambda T: 1e18*(T[0]-T[1])],
                           [lambda T: 0.0, lambda T: 0.0]]
    densities = np.r_[[7000.0]*5, [2300.0]*7]
    d_x_grid = 1e-9*np.ones(N-1)
    dAdz = np.linspace(1, 0, N)
    args = (N, K, d_x_grid, thermal_conds, therm_cond_vector, heat_capacities,
            sub_system_coupling, densities, indices, dAdz, np.r_[1.0], np.r_[0.0], np.r_[1e-13],
            0, 0, 0, 0, None, None)
    dudt = heat_scipy.odefunc(0.0, u.reshape(N*K, order='F'), *args)

    # point-wise reference
    uu = u.copy()
    ks = np.zeros((N, K))
    cs = np.zeros((N, K))
    src = np.zeros((N, K))
    from udkm1Dsim.helpers import multi_gauss
    src[:, 0] = dAdz*multi_gauss(0.0, s=np.r_[1e-13], x0=np.r_[0.0], A=np.r_[1.0])
    for ii in range(N):
        idx = indices[ii]
        for iii in range(K):
            ks[ii, iii] = thermal_conds[idx][iii](uu[ii, iii])
            cs[ii, iii] = heat_capacities[idx][iii](uu[ii, iii])
            src[ii, iii] += sub_system_coupling[idx][iii](uu[ii, :])
    ref = np.zeros((N, K))
    ref[0] = (ks[0]*(uu[1]-uu[0])/d_x_grid[0]**2 + src[0])/cs[0]/densities[0]
    ref[-1] = (ks[-1]*(uu[-2]-uu[-1])/d_x_grid[-1]**2 + src[-1])/cs[-1]/densities[-1]
    for ii in range(1, N-1):
        ref[ii] = ((ks[ii+1]*(uu[ii+1]-uu[ii])/d_x_grid[ii]
                    - ks[ii]*(uu[ii]-uu[ii-1])/d_x_grid[ii-1])
                   / ((d_x_grid[ii]+d_x_grid[ii-1])/2) + src[ii])/cs[ii]/densities[ii]
    assert np.allclose(dudt, ref.reshape(N*K, order='F'))


def test_jacobian_sparsity():
    """a node couples to its neighbours within a sub-system and to all
    sub-systems of the node"""
    N, K = 5, 3
    sparsity = heat_scipy.jacobian_sparsity(N, K).toarray()
    assert sparsity.shape == (N*K, N*K)
    for k in range(K):
        for kk in range(K):
            block = sparsity[k*N:(k+1)*N, kk*N:(kk+1)*N]
            if k == kk:
                distance = np.abs(np.subtract.outer(np.arange(N), np.arange(N)))
                assert np.array_equal(block != 0, distance <= 1)
            else:
                assert np.array_equal(block != 0, np.eye(N, dtype=bool))


@pytest.mark.parametrize('eff_spin', [0.5, 1.0, 3.5])
def test_mean_field_magnetization(eff_spin):
    """the vectorized solver agrees with a root finder and has the right
    limits"""
    reduced_temps = np.r_[0.0, 0.1, 0.5, 0.9, 0.999, 1.0, 1.5]
    mf = mean_field.mean_field_magnetization(reduced_temps, eff_spin)
    assert mf[0] == 1.0
    assert np.all(np.diff(mf[:-1]) < 0)
    assert np.allclose(mf[5:], 0)
    a = 3*eff_spin/(eff_spin+1)
    for t, m in zip(reduced_temps[1:5], mf[1:5]):
        root = fsolve(lambda x: x - mean_field.brillouin(a*x/t, eff_spin), np.sqrt(1-t))
        assert np.isclose(m, root.item(), atol=1e-8)
    # the table-based map interpolates the same values
    mf_map = mean_field.mean_field_mag_map(reduced_temps*100, 100, eff_spin)
    assert np.allclose(mf_map, mf, atol=1e-5)


def test_mean_field_coupled():
    """the coupled solver reduces to the single one without coupling, solves
    the self-consistent equations, and a GdFeCo-like ferrimagnet has a
    compensation temperature below its ordering temperature"""
    import scipy.constants as constants
    # decoupled sublattices are two independent ferromagnets
    J = np.diag([4e-20, 1e-20])
    spins = np.r_[1.5, 3.5]
    temps = np.r_[100.0, 500.0, 900.0]
    coupled = mean_field.mean_field_magnetization_coupled(temps, J, spins)
    for a in range(2):
        tc = mean_field.ordering_temperature(J[a:a+1, a:a+1], spins[a:a+1])
        single = mean_field.mean_field_magnetization(temps/tc, spins[a])
        assert np.allclose(coupled[:, a], single, atol=1e-8)
    assert np.allclose(mean_field.sublattice_signs(J, spins), [1, 1])

    # GdFeCo-like ferrimagnet (Atxitia et al. 2012, x = 0.25, z = 12)
    J = np.array([[4.05e-20, -3.27e-21], [-9.81e-21, 3.78e-21]])
    tc = mean_field.ordering_temperature(J, spins)
    factors = (spins + 1)/(3*spins)
    assert np.isclose(tc, np.max(np.linalg.eigvals(factors[:, None]*J)).real/constants.k)
    assert np.allclose(mean_field.sublattice_signs(J, spins), [1, -1])
    temps = np.linspace(1, tc*1.1, 400)
    m = mean_field.mean_field_magnetization_coupled(temps, J, spins)
    below = temps < tc
    assert np.all(m[below, 0] > 0) and np.all(m[below, 1] < 0)
    assert np.allclose(m[~below], 0)
    # self-consistency
    beta = 1/(constants.k*temps[below])[:, None]
    residual = m[below] - mean_field.brillouin(beta*(m[below] @ J.T), spins)
    assert np.max(np.abs(residual)) < 1e-8
    # the rare-earth sublattice (large moment) dominates at low temperature
    # and decays faster, so the net magnetization changes sign
    net = 1.0*m[below, 0] + 2.0*m[below, 1]
    assert net[0] < 0 and net[-1] > 0
    # the table-based map interpolates the solver
    mapped = mean_field.mean_field_mag_map_coupled(temps, J, spins)
    assert np.allclose(mapped, m, atol=1e-4)


def test_langevin_is_classical_limit():
    x = np.r_[1e-6, 1e-4, 0.1, 1.0, 10.0]
    assert np.allclose(mean_field.langevin(x), mean_field.brillouin(x, 1e6), atol=1e-5)
    assert np.allclose(mean_field.dlangevin_dx(x), mean_field.dbrillouin_dx(x, 1e6), atol=1e-5)
    assert np.allclose(mean_field.brillouin(x, np.inf), mean_field.langevin(x))
    assert np.allclose(mean_field.dbrillouin_dx(x, np.inf), mean_field.dlangevin_dx(x))
    assert np.all(np.isfinite(mean_field.langevin(np.r_[0.0, 1e-12, 500.0])))
    # classical ordering temperature J/(3 k_B) and the Langevin mean field
    import scipy.constants as constants
    J = 3*constants.k*500.0
    assert np.isclose(mean_field.ordering_temperature([[J]], [np.inf]), 500.0)
    m = mean_field.mean_field_magnetization_coupled(np.r_[250.0], [[J]], [np.inf])[0, 0]
    assert np.isclose(m, mean_field.langevin(J*m/(constants.k*250.0)), atol=1e-8)


def test_equilibrium_tables():
    """the equilibrium tables reproduce the Brillouin mean field of the
    layer's spin, their classical limit S -> inf is the Langevin one with
    Garanin's damping parameters and the quantum damping parameters of Nieves
    et al. have the right limits"""
    import scipy.constants as constants
    lam = np.r_[0.02]
    mu = np.r_[0.5*9.274e-24]
    grid = np.linspace(1, 1300, 1300)
    Tc = 650.0
    for S in (0.5, 4.5, 1e4, np.inf):
        J = np.array([[(3.0 if np.isinf(S) else 3*S/(S+1))*constants.k*Tc]])
        tables = mean_field.equilibrium_tables(grid, J, [S], mu, lam, np.ones(1))
        me, a_par, a_perp, chi = tables[0]
        assert np.allclose(me, mean_field.mean_field_magnetization(grid/Tc, S), atol=1e-5)
        k_tc = np.searchsorted(grid, Tc)
        # T -> 0: no longitudinal damping; both parameters meet 2 lambda/3 at T_C
        assert a_par[0] < 1e-4
        assert np.isclose(a_par[k_tc-1], a_perp[k_tc-1], atol=1e-3)
        assert np.allclose(a_par[k_tc:], 2*lam*grid[k_tc:]/(3*Tc))
        assert np.allclose(a_perp[k_tc:], 2*lam*grid[k_tc:]/(3*Tc))
        # the susceptibility is positive, peaks at T_C (where it is capped)
        # and decays above it
        assert np.all(chi > 0)
        assert np.argmax(chi) in (k_tc - 1, k_tc)
        assert chi[k_tc] == mean_field.CHI_MAX
        assert chi[-1] < chi[k_tc + 100]
        below = grid < Tc
        zeta = J[0, 0]*me/(constants.k*grid)
        dB = mean_field.dbrillouin_dx(zeta, S)
        with np.errstate(divide='ignore'):
            reference = mu[0]*dB/(constants.k*grid - J[0, 0]*dB)
        assert np.allclose(chi[below], reference[below])
        if np.isinf(S):
            # Garanin's classical LLB
            assert np.allclose(a_par[below], 2*lam*grid[below]/(3*Tc))
            assert np.allclose(a_perp[below], lam*(1 - grid[below]/(3*Tc)))
            classical = tables
        elif S == 1e4:
            large_spin = tables
        elif S == 0.5:
            # the quantum transverse damping vanishes at T -> 0
            assert a_perp[0] < 1e-4
    # S = 1e4 is the classical limit for T >> T_C/S (Nieves et al. 2014):
    # magnetization and damping above 50 K, the susceptibility also away from
    # its divergence at T_C
    warm = grid > 50
    assert np.allclose(large_spin[:, 0:3, warm], classical[:, 0:3, warm], rtol=1e-3, atol=1e-5)
    away = warm & (np.abs(grid - Tc) > 10)
    assert np.allclose(large_spin[:, 3, away], classical[:, 3, away], rtol=2e-2)

    # two coupled sublattices: the classical tables of the GdFeCo set of
    # Raposo et al. 2022 (T_C = 603 K, m_e(300 K) = 0.801/0.623)
    x = np.r_[0.75, 0.25]
    J = 12*np.array([[x[0]*2.59e-21, x[1]*-1.13e-21], [x[0]*-1.13e-21, x[1]*1.35e-21]])
    tables = mean_field.equilibrium_tables(grid, J, [np.inf, np.inf], np.r_[1.92, 7.63]*9.274e-24,
                                           [0.02, 0.02], np.ones(2))
    assert abs(mean_field.ordering_temperature(J, [np.inf, np.inf]) - 603) < 2
    k300 = np.argmin(np.abs(grid - 300))
    assert np.allclose(tables[:, 0, k300], [0.801, 0.623], atol=2e-3)
    # padding
    padded = mean_field.equilibrium_tables(grid, J, [np.inf, np.inf],
                                           np.r_[1.92, 7.63]*9.274e-24, [0.02, 0.02],
                                           np.r_[1.0, 0.0])
    assert np.allclose(padded[1, 0:3], 0) and np.allclose(padded[1, 3], 1)
    assert np.allclose(padded[0, 0], mean_field.mean_field_magnetization(
        grid/mean_field.ordering_temperature(J[:1, :1], [np.inf]), np.inf), atol=1e-6)

    # the grid of the tables contains the ordering temperatures and is dense
    # around them
    tgrid = mean_field.temperature_grid(1500.0, [630.0, 0.0, 1024.0])
    assert np.all(np.diff(tgrid) > 0)
    assert 630.0 in tgrid and 1024.0 in tgrid
    assert tgrid[0] == 1.0 and tgrid[-1] <= 1500.0
    near = tgrid[np.abs(tgrid - 630.0) < 1.0]
    assert len(near) > 20


def test_brillouin_limits():
    x = np.r_[-1e-9, 0.0, 1e-9, 1e-3, 1.0, 50.0]
    for S in (0.5, 2.0):
        b = mean_field.brillouin(x, S)
        assert np.all(np.isfinite(b))
        assert np.isclose(b[1], 0.0)
        assert np.isclose(b[-1], 1.0)
        assert np.isclose(b[3], (S+1)/(3*S)*1e-3, rtol=1e-3)
        dbdx = mean_field.dbrillouin_dx(x, S)
        assert np.all(np.isfinite(dbdx))
        assert np.isclose(dbdx[1], (S+1)/(3*S))
        assert np.isclose(dbdx[-1], 0.0)
