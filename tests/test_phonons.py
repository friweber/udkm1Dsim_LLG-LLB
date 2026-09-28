#!/usr/bin/env python

import numpy as np
import pytest

import udkm1Dsim as ud
from udkm1Dsim import Phonon, PhononAna, PhononNum, u
from udkm1Dsim.simulations.kernels import HAS_NUMBA

# fixtures


@pytest.fixture(scope='module')
def phonon(structure, tmp_path_factory):
    return Phonon(structure, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                  save_data=True, disp_messages=True, progress_bar=True,
                  )


@pytest.fixture(scope='module')
def phonon_num(structure, tmp_path_factory):
    return PhononNum(structure, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                     save_data=True, disp_messages=True, progress_bar=True,
                     )


@pytest.fixture(scope='module')
def phonon_ana(structure, tmp_path_factory):
    return PhononAna(structure, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                     save_data=True, disp_messages=True, progress_bar=True,
                     )


@pytest.fixture(scope='module')
def delays():
    return np.r_[-1:10:0.01]*u.ps


@pytest.fixture(scope='module')
def distances(structure):
    dists, _, _ = structure.get_distances_of_layers()
    return dists


@pytest.fixture(scope='module')
def temp_map(delays, distances):
    return np.zeros((len(delays), len(distances)))


@pytest.fixture(scope='module')
def strain_map(delays, distances):
    return np.zeros((len(delays), len(distances)))


# tests


# Phonon


def test_phonon_str(phonon):
    phonon.__str__()


def test_get_hash(phonon, delays, distances, temp_map):
    phonon.get_hash(delays, temp_map, temp_map)


def test_get_all_strains_per_unique_layer(phonon, strain_map):
    assert np.allclose(phonon.get_all_strains_per_unique_layer(strain_map), [])


def test_get_reduced_strains_per_unique_layer(phonon, strain_map):
    assert np.allclose(phonon.get_reduced_strains_per_unique_layer(strain_map), [])


def test_check_temp_maps(phonon, temp_map, delays):
    phonon.check_temp_maps(temp_map, temp_map, delays)


def test_calc_sticks_from_temp_map(phonon, temp_map):
    phonon.calc_sticks_from_temp_map(temp_map, temp_map)


# PhononNum


def test_phonon_num_str(phonon_num):
    phonon_num.__str__()


def test_phonon_num_get_strain_map(phonon_num, delays, temp_map):
    phonon_num.get_strain_map(delays, temp_map, temp_map)
    phonon_num.force_recalc = False
    phonon_num.get_strain_map(delays, temp_map, temp_map)


def test_phonon_num_backend(phonon_num, delays, temp_map):
    assert phonon_num.backend == 'scipy'
    with pytest.raises(ValueError):
        phonon_num.backend = 'matlab'
    phonon_num.backend = 'numba'
    if HAS_NUMBA:
        assert phonon_num.backend == 'numba'
    else:
        assert phonon_num.backend == 'scipy'
    # the backend is not part of the hash
    hash_numba = phonon_num.get_hash(delays, temp_map, temp_map)
    phonon_num.backend = 'scipy'
    assert phonon_num.get_hash(delays, temp_map, temp_map) == hash_numba


def make_film(damping=0.0, higher_orders=None, thickness=1.0):
    """a 20 nm film on a 50 nm substrate of layers of the given thickness [nm]
    with a step-like heating of the film"""
    atom = ud.Atom('Fe')
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 1e-5,
             'sub_system_coupling': 0, 'sound_vel': 5*u.nm/u.ps,
             'phonon_damping': damping*u.kg/u.s}
    film = ud.AmorphousLayer('film', 'film', thickness=thickness*u.nm,
                             density=8000*u.kg/u.m**3, atom=atom, **props)
    if higher_orders is not None:
        film.set_ho_spring_constants(higher_orders)
    substrate = ud.AmorphousLayer('sub', 'sub', thickness=thickness*u.nm,
                                  density=2300*u.kg/u.m**3, atom=atom, **props)
    S = ud.Structure('film')
    S.add_sub_structure(film, int(round(20/thickness)))
    S.add_sub_structure(substrate, int(round(50/thickness)))
    return S


def film_temperatures(S, delays):
    """temperature and differential temperature map of a 100 K step in the
    film at t = 0"""
    t = delays.to('s').magnitude
    L = S.get_number_of_layers()
    film = S.get_all_positions_per_unique_layer()['film']
    temp_map = 300*np.ones((len(t), L))
    temp_map[np.ix_(t >= 0, film)] += 100
    delta_temp_map = np.zeros_like(temp_map)
    delta_temp_map[1:] = np.diff(temp_map, axis=0)
    return temp_map, delta_temp_map


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
@pytest.mark.parametrize('higher_orders', [None, [0.5e12, -2e22]])
def test_phonon_num_backends_agree(higher_orders, tmp_path):
    """both backends solve the same equations of motion, with and without
    anharmonic springs"""
    S = make_film(damping=0.0, higher_orders=higher_orders)
    delays = np.r_[-1:15:0.05]*u.ps
    temp_map, delta_temp_map = film_temperatures(S, delays)
    results = []
    for backend in ('scipy', 'numba'):
        phonon = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                           progress_bar=False)
        phonon.backend = backend
        phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-12})
        results.append(phonon.get_strain_map(delays, temp_map, delta_temp_map))
    assert np.all(np.isfinite(results[0]))
    # the film expands by about 1e-3 and launches a strain wave into the substrate
    assert np.max(results[0]) > 5e-4
    assert np.max(np.abs(results[0][:, 20:])) > 1e-4
    assert np.allclose(results[0], results[1], atol=1e-6)


def test_phonon_num_expansion_and_wave(tmp_path):
    """the film ends up with the quasi-static thermal expansion and the
    strain wave travels at the sound velocity"""
    S = make_film(damping=0.0)
    delays = np.r_[-1:15:0.05]*u.ps
    temp_map, delta_temp_map = film_temperatures(S, delays)
    phonon = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                       progress_bar=False)
    phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-12})
    strain_map = phonon.get_strain_map(delays, temp_map, delta_temp_map)
    # only_heat gives the quasi-static expansion the dynamics oscillate around
    static = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                       progress_bar=False, only_heat=True)
    quasi_static = static.get_strain_map(delays, temp_map, delta_temp_map)
    t = delays.to('s').magnitude
    assert np.isclose(np.mean(strain_map[t > 8e-12, 0:20]), quasi_static[-1, 0], rtol=0.2)
    # the front of the strain wave has covered ~5 nm/ps into the substrate
    front = np.flatnonzero(np.abs(strain_map[np.argmin(np.abs(t - 6e-12)), 20:]) > 1e-5)
    assert 25 <= front.max() <= 40


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
def test_phonon_num_default_tolerances_are_stable(tmp_path):
    """with the default tolerances the adaptive step of an explicit scheme
    exceeds the stability limit of an undamped chain of thin unit cells -
    the picometer shifts are invisible to the absolute tolerance - so the
    numba kernel bounds the step by the highest eigenfrequency of the chain"""
    from udkm1Dsim.simulations.kernels import phonon_numba
    S = make_film(damping=0.0, thickness=0.2)
    delays = np.r_[-1:30:1]*u.ps
    temp_map, delta_temp_map = film_temperatures(S, delays)
    phonon = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                       progress_bar=False)
    phonon.backend = 'numba'
    strain_map = phonon.get_strain_map(delays, temp_map, delta_temp_map)
    assert np.all(np.isfinite(strain_map))
    assert 5e-4 < np.max(np.abs(strain_map)) < 5e-3
    # the bound follows from the sound velocity and the unit cell thickness
    masses = S.get_layer_property_vector('_mass_unit_area')
    springs = S.get_layer_property_vector('spring_const')
    step = phonon_numba.stability_time_step(springs, masses)
    omega = 2*5e3/0.2e-9  # 2 v/c of the uniform chain
    assert 0.3/omega < step < 1.0/omega


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
def test_phonon_num_fixed_step(tmp_path):
    """the fixed-step rk4 integrator of the numba kernel agrees with the
    adaptive one for a small enough step"""
    S = make_film()
    delays = np.r_[-1:5:0.05]*u.ps
    temp_map, delta_temp_map = film_temperatures(S, delays)
    results = []
    for options in ({'method': 'rk45', 'max_step': None}, {'method': 'rk4', 'max_step': 5e-15}):
        phonon = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                           progress_bar=False)
        phonon.backend = 'numba'
        phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-12})
        phonon.backend_options = options
        results.append(phonon.get_strain_map(delays, temp_map, delta_temp_map))
    assert np.allclose(results[0], results[1], atol=1e-6)
    with pytest.raises(ValueError):
        phonon.backend_options = {'method': 'euler'}
        phonon.get_strain_map(delays, temp_map, delta_temp_map)


# PhononAna


def test_phonon_ana_str(phonon_ana):
    phonon_ana.__str__()


def test_phonon_ana_get_strain_map(phonon_ana, delays, temp_map):
    phonon_ana.get_strain_map(delays, temp_map, temp_map)
    phonon_ana.force_recalc = False
    phonon_ana.get_strain_map(delays, temp_map, temp_map)


def test_phonon_ana_get_energy_per_eigenmode(phonon_ana, delays, temp_map):
    _, A, B = phonon_ana.get_strain_map(delays, temp_map, temp_map)
    phonon_ana.get_energy_per_eigenmode(A, B)
