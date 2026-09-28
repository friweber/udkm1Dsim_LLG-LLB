#!/usr/bin/env python

import numpy as np
import pytest

import udkm1Dsim as ud
from udkm1Dsim import LLB, LLG, u
from udkm1Dsim.simulations.kernels import HAS_NUMBA, magnetization_scipy

# fixtures


@pytest.fixture(scope='module')
def magnetic_structure():
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 0, 'sub_system_coupling': 0,
             'eff_spin': 0.5, 'curie_temp': 630*u.K, 'lamda': 0.005,
             'mag_moment': 0.393*u.bohr_magneton, 'aniso_exponent': 3,
             'anisotropy': [0.45e6, 0, 0]*u.J/u.m**3, 'exch_stiffness': 5e-14*u.J/u.m,
             'mag_saturation': 5e5*u.J/u.T/u.m**3, 'gilbert_damping': 0.02}
    atom = ud.Atom('Ni', mag_amplitude=1, mag_phi=90*u.deg, mag_gamma=0*u.deg)
    layer = ud.AmorphousLayer('Ni', 'Ni', thickness=1*u.nm, density=7000*u.kg/u.m**3,
                              atom=atom, **props)
    S = ud.Structure('Ni')
    S.add_sub_structure(layer, 50)
    return S


@pytest.fixture(scope='module')
def delays():
    return np.r_[0:20:0.1]*u.ps


@pytest.fixture(scope='module')
def temp_map(magnetic_structure, delays):
    L = magnetic_structure.get_number_of_layers()
    return 300 + 300*np.exp(-np.linspace(0, 4, len(delays)))[:, np.newaxis]*np.ones((1, L))


def make(cls, S, backend, tmp_path_factory):
    sim = cls(S, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
              save_data=False, disp_messages=False, progress_bar=False)
    sim.backend = backend
    return sim


# benchmarks


def test_calc_mean_field_mag_map(benchmark, magnetic_structure, temp_map, tmp_path_factory):
    llb = make(LLB, magnetic_structure, 'scipy', tmp_path_factory)
    benchmark(llb.calc_mean_field_mag_map, temp_map)


def test_llb_rhs_scipy(benchmark, magnetic_structure, temp_map, delays, tmp_path_factory):
    llb = make(LLB, magnetic_structure, 'scipy', tmp_path_factory)
    L = magnetic_structure.get_number_of_layers()
    P = llb.num_sublattices()
    params = llb.get_magnetic_parameters(np.ones(L, dtype=bool), temp_max=np.max(temp_map))
    inputs = magnetization_scipy.prepare_inputs(delays.to('s').magnitude, L, P,
                                                np.r_[0, 0, 1.0], temp_map=temp_map)
    y = np.tile(np.r_[1.0, 0.0, 0.0], L*P)
    benchmark(magnetization_scipy.llb_rhs, 1e-12, y, inputs, params)


@pytest.mark.parametrize('backend', ['scipy', pytest.param(
    'numba', marks=pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed'))])
def test_llb_solve(benchmark, backend, magnetic_structure, temp_map, delays, tmp_path_factory):
    llb = make(LLB, magnetic_structure, backend, tmp_path_factory)
    # warm up the numba compilation outside of the timing
    llb.calc_magnetization_map(delays[0:3], temp_map[0:3], H_ext=np.r_[0, 0, 1.0])
    benchmark(llb.calc_magnetization_map, delays, temp_map, H_ext=np.r_[0, 0, 1.0])


@pytest.mark.parametrize('backend', ['scipy', pytest.param(
    'numba', marks=pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed'))])
def test_llg_solve(benchmark, backend, magnetic_structure, delays, tmp_path_factory):
    llg = make(LLG, magnetic_structure, backend, tmp_path_factory)
    llg.calc_magnetization_map(delays[0:3], H_ext=np.r_[0, 0, 1.0])
    benchmark(llg.calc_magnetization_map, delays, H_ext=np.r_[0, 0, 1.0])
