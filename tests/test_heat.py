#!/usr/bin/env python

import numpy as np
import pytest
from pint.testing import assert_allclose

import udkm1Dsim as ud
from udkm1Dsim import Heat, u
from udkm1Dsim.simulations.kernels import HAS_NUMBA, heat_scipy

# fixtures


@pytest.fixture(scope='module')
def heat(structure, tmp_path_factory):
    return Heat(structure, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                save_data=True, disp_messages=True, progress_bar=True,
                )


# tests


def test_heat_str(heat):
    heat.__str__()


def test_get_hash(heat):
    heat.get_hash(np.r_[0:10:1], 300)


def test_backend(heat):
    assert heat.backend == 'scipy'

    with pytest.raises(ValueError):
        heat.backend = 'matlab'

    heat.backend = 'numba'
    if HAS_NUMBA:
        assert heat.backend == 'numba'
    else:
        # without numba being installed the backend falls back to scipy
        assert heat.backend == 'scipy'

    heat.backend = 'scipy'
    assert heat.backend == 'scipy'


def test_get_hash_is_backend_independent(heat):
    """both backends must yield the same results, hence cached results must
    not be invalidated by a change of the backend"""
    hash_scipy = heat.get_hash(np.r_[0:10:1], 300)
    heat.backend = 'numba'
    assert heat.get_hash(np.r_[0:10:1], 300) == hash_scipy
    heat.backend = 'scipy'


def test_check_initial_temperature(heat):
    assert np.allclose(heat.check_initial_temperature(300), 300)
    with pytest.raises(ValueError):
        heat.check_initial_temperature(np.r_[300, 300])


def test_check_excitation(heat):
    heat.heat_diffusion = False
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    res, fluence, delay_pump, pulse_width = heat.check_excitation(np.r_[-10:10:1]*u.ps)
    assert np.allclose(fluence, [70.71067812])
    assert np.allclose(delay_pump, [0.])
    assert np.allclose(pulse_width, [0.])

    heat.heat_diffusion = True
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [1]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 's',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    res, fluence, delay_pump, pulse_width = heat.check_excitation(np.r_[-10:10:1]*u.ps)
    assert np.allclose(fluence, [70.71067812])
    assert np.allclose(delay_pump, [0.])
    assert np.allclose(pulse_width, [1.0e-12])

    with pytest.raises(Warning):
        heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                           'delay_pump': [0]*u.ps,
                           'pulse_width': [1]*u.ps,
                           'wavelength': 800*u.nm,
                           'polarization': 'elliptical',
                           'theta': 45*u.deg,
                           'multilayer_absorption': True,
                           'backside': False}


def test_get_absorption_profile(heat):
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': False,
                       'backside': False}
    heat.get_absorption_profile()

    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': False,
                       'backside': True}
    heat.get_absorption_profile()

    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    heat.get_absorption_profile()

    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': True}
    heat.get_absorption_profile()

    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 's',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    heat.get_absorption_profile()

    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': False,
                       'backside': False}
    heat.get_absorption_profile(distances=np.r_[0:10e-9:1e-10])


def test_get_temperature_after_delta_excitation(heat):
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    heat.get_temperature_after_delta_excitation(10, 300)
    heat.get_temperature_after_delta_excitation(10, 300, distances=np.r_[0:10e-9:1e-10])


def test_get_temp_map(heat):
    delays = np.r_[-1:10:0.01]*u.ps
    init_temp = 300*u.K
    heat.heat_diffusion = False
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    heat.get_temp_map(delays, init_temp)

    # load data from cache
    heat.force_recalc = False
    heat.get_temp_map(delays, init_temp)


@pytest.mark.skip(reason="takes too much time in CI")
def test_get_diffusion_temp_map(heat):
    delays = np.r_[-1:10:0.01]*u.ps
    init_temp = 300*u.K
    heat.heat_diffusion = True
    heat.excitation = {'fluence': [10]*u.mJ/u.cm**2,
                       'delay_pump': [0]*u.ps,
                       'pulse_width': [0]*u.ps,
                       'wavelength': 800*u.nm,
                       'polarization': 'p',
                       'theta': 45*u.deg,
                       'multilayer_absorption': True,
                       'backside': False}
    heat.get_temp_map(delays, init_temp)


def test_calc_energy_map(heat):
    dists, _, _ = heat.S.get_distances_of_layers()
    temp_map = np.zeros((10, len(dists)))
    heat.calc_energy_map(temp_map, 0)


def test_calc_energy_flux_map(heat):
    delays = np.r_[-1:10:0.01]*u.ps
    dists, _, _ = heat.S.get_distances_of_layers()

    temp_map = np.zeros((len(delays), len(dists)))
    delta_map = temp_map
    heat.calc_energy_flux_map(temp_map, delta_map, delays)


def test_ode_func(heat):
    t = np.r_[0:1]
    u = np.r_[0:2]
    N = 2
    K = 1
    d_x_grid = np.r_[0.5, 0.5]
    thermal_conds = [[lambda T: 1], [lambda T: 1]]
    therm_cond_vector = [[False], [False]]
    heat_capacities = [[lambda T: 1], [lambda T: 1]]
    sub_system_coupling = [[lambda T: 1], [lambda T: 1]]
    densities = np.r_[1:3]
    indices = np.r_[0:2]
    dAdz = np.r_[0:2]
    fluence = np.r_[1]
    delay_pump = np.r_[0]
    pulse_length = np.r_[1]
    bc_top_type = 'isolator'
    bc_top_value = np.r_[1]
    bc_bottom_type = 'isolator'
    bc_bottom_value = np.r_[1]
    pbar = None
    state = (0, 1)

    heat_scipy.odefunc(t, u, N, K, d_x_grid, thermal_conds, therm_cond_vector,
                       heat_capacities, sub_system_coupling, densities, indices,
                       dAdz, fluence, delay_pump, pulse_length, bc_top_type,
                       bc_top_value, bc_bottom_type, bc_bottom_value, pbar, state)


def test_backends_agree(tmp_path_factory):
    """both backends solve the same equations, so on a physically sensible
    sample they must agree to their discretization errors

    The shared ``structure`` fixture is not usable here: its heat capacity of
    10 J/(kg K) drives the temperature negative under any real fluence, so it
    says nothing about either integrator.
    """
    if not HAS_NUMBA:
        pytest.skip('numba is not installed')

    atom = ud.Atom('Fe')
    metal = ud.AmorphousLayer(
        'metal', 'metal', thickness=1*u.nm, density=7000*u.kg/u.m**3, atom=atom,
        heat_capacity='455.2 + 0.112*T', therm_cond=5.72*u.W/(u.m*u.K),
        sub_system_coupling=0, lin_therm_exp=1e-5, opt_pen_depth=25*u.nm,
        opt_ref_index=2.44+4.32j)
    insulator = ud.AmorphousLayer(
        'insulator', 'insulator', thickness=1*u.nm, density=5000*u.kg/u.m**3,
        atom=atom, heat_capacity='733.73 + 0.0248*T',
        therm_cond=12*u.W/(u.m*u.K), sub_system_coupling=0, lin_therm_exp=1e-5,
        opt_pen_depth=np.inf*u.nm, opt_ref_index=2.1+0j)
    S = ud.Structure('two materials')
    S.add_sub_structure(metal, 10)
    S.add_sub_structure(insulator, 20)

    temp_maps = []
    for backend in ('scipy', 'numba'):
        h = Heat(S, force_recalc=True,
                 cache_dir=tmp_path_factory.mktemp('cache'), save_data=False,
                 disp_messages=False, progress_bar=False)
        h.heat_diffusion = True
        h.intp_at_interface = 1
        h.backend = backend
        h.excitation = {'fluence': [3]*u.mJ/u.cm**2,
                        'delay_pump': [0]*u.ps,
                        'pulse_width': [0.25]*u.ps,
                        'wavelength': 800*u.nm,
                        'theta': 45*u.deg,
                        'multilayer_absorption': True,
                        'backside': False}
        temp_maps.append(h.calc_temp_map(np.r_[-0.5:1:0.25]*u.ps, 300*u.K)[0])

    # the temperature must stay physical in both
    for temp_map in temp_maps:
        assert np.all(temp_map > 290)

    assert np.allclose(temp_maps[0], temp_maps[1], rtol=0.05)


@pytest.mark.parametrize('backend', ['scipy', 'numba'])
def test_pulse_on_coarse_delay_grid(backend, tmp_path_factory):
    """the absorbed energy of a short pulse must not depend on the delay grid:
    the scipy solver started the pulse interval at the previous delay, where
    the source is zero, and stepped over the whole pulse"""
    if backend == 'numba' and not HAS_NUMBA:
        pytest.skip('numba is not installed')
    atom = ud.Atom('Fe')
    film = ud.AmorphousLayer('film', 'film', thickness=3*u.nm, density=5900*u.kg/u.m**3,
                             atom=atom, heat_capacity=560*u.J/u.kg/u.K,
                             therm_cond=7.4*u.W/(u.m*u.K), lin_therm_exp=1e-5,
                             sub_system_coupling=0, opt_pen_depth=1*u.um)
    S = ud.Structure('film')
    S.add_sub_structure(film, 20)

    # the film is isolated, so the energy of the pulse stays in it
    F = 2.84e-3/1e-4
    d = 60e-9
    expected = F*(1 - np.exp(-d/1e-6))/(5900*560*d)
    for delays in (np.r_[-20:0:2, 0:20:0.5], np.r_[-2:20:0.05]):
        h = Heat(S, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                 save_data=False, disp_messages=False, progress_bar=False)
        h.heat_diffusion = True
        h.backend = backend
        h.excitation = {'fluence': [2.84]*u.mJ/u.cm**2, 'delay_pump': [0]*u.ps,
                        'pulse_width': [0.1]*u.ps, 'multilayer_absorption': False,
                        'wavelength': 800*u.nm, 'theta': 90*u.deg}
        temp_map, _ = h.get_temp_map(delays*u.ps, 300*u.K)
        assert np.isclose(np.mean(temp_map[-1]) - 300, expected, rtol=1e-2)


@pytest.mark.parametrize('backend', ['scipy', 'numba'])
def test_two_temperature_model_conserves_energy(backend, tmp_path_factory):
    """hot electrons of a metal next to an insulator with a dummy electron
    sub-system:

    * the dummy sub-system without coupling and conduction has exactly zero
      Jacobian columns, for which the internal finite differences of
      solve_ivp overflowed and the implicit scipy solver failed with a
      singular matrix
    * the numba kernel linearised the electron-phonon coupling such that the
      two sub-systems did not exchange the same energy and created 2.5 % of
      the absorbed energy
    """
    if backend == 'numba' and not HAS_NUMBA:
        pytest.skip('numba is not installed')
    atom = ud.Atom('Fe')
    metal = ud.AmorphousLayer(
        'metal', 'metal', thickness=1*u.nm, density=8960*u.kg/u.m**3, atom=atom,
        heat_capacity=['lambda T: 0.0108*T', 385*u.J/u.kg/u.K],
        therm_cond=['lambda T: 390*(T[0]/T[1])', 20*u.W/(u.m*u.K)],
        sub_system_coupling=['lambda T: 1e17*(T[1]-T[0])', 'lambda T: 1e17*(T[0]-T[1])'],
        lin_therm_exp=[0, 1e-5], opt_pen_depth=15*u.nm, opt_ref_index=0.25+5j)
    insulator = ud.AmorphousLayer(
        'insulator', 'insulator', thickness=1*u.nm, density=5900*u.kg/u.m**3, atom=atom,
        heat_capacity=[1*u.J/u.kg/u.K, 560*u.J/u.kg/u.K], therm_cond=[0, 7*u.W/(u.m*u.K)],
        sub_system_coupling=[0, 0], lin_therm_exp=[0, 1e-5], opt_pen_depth=np.inf*u.m,
        opt_ref_index=2+0j)
    S = ud.Structure('metal on insulator')
    S.add_sub_structure(metal, 20)
    S.add_sub_structure(insulator, 40)

    h = Heat(S, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
             save_data=False, disp_messages=False, progress_bar=False)
    h.heat_diffusion = True
    h.backend = backend
    h.excitation = {'fluence': [10]*u.mJ/u.cm**2, 'delay_pump': [0]*u.ps,
                    'pulse_width': [0.1]*u.ps, 'multilayer_absorption': False,
                    'wavelength': 800*u.nm, 'theta': 90*u.deg}
    delays = np.r_[-5:5:0.1, 5:2000:5]*u.ps
    temp_map, _ = h.get_temp_map(delays, 300*u.K)
    assert np.all(np.isfinite(temp_map))
    # the dummy electrons of the insulator are untouched, its phonons heat up
    assert np.allclose(temp_map[:, 20:, 0], 300)
    assert np.max(temp_map[-1, 20:, 1]) > 301

    # the isolated sample keeps the absorbed energy [J/m^2]
    absorbed = 10e-3/1e-4*(1 - np.exp(-20/15))
    T = temp_map[-1]
    stored = 1e-9*(8960*np.sum(0.0054*(T[:20, 0]**2 - 300**2) + 385*(T[:20, 1] - 300))
                   + 5900*np.sum(T[20:, 0] - 300 + 560*(T[20:, 1] - 300)))
    assert np.isclose(stored, absorbed, rtol=5e-3)


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
def test_numba_functions_in_coupling(tmp_path_factory):
    """the microscopic three-temperature model writes the magnetization rate
    with exp(), which the generated numba source must be able to call"""
    atom = ud.Atom('Ni')
    Tc, R = 630, 17.2e12
    ni = ud.AmorphousLayer(
        'Ni', 'Ni', thickness=1*u.nm, density=8900*u.kg/u.m**3, atom=atom,
        heat_capacity=['0.12*T', 444*u.J/u.kg/u.K, 1/8900],
        therm_cond=[90*u.W/(u.m*u.K), 5*u.W/(u.m*u.K), 0],
        sub_system_coupling=['-8e17*(T_0-T_1)', '8e17*(T_0-T_1)',
                             f'{R:g}*T_2*T_1/{Tc:g}*(1-T_2*(1+2/(exp(2*T_2*{Tc:g}/T_0)-1)))'],
        lin_therm_exp=[0, 1e-5, 0], opt_pen_depth=15*u.nm, opt_ref_index=2.9+3.4j)
    S = ud.Structure('Ni')
    S.add_sub_structure(ni, 5)

    init_temp = np.ones((5, 3))
    init_temp[:, :2] = 300
    init_temp[:, 2] = 0.9659  # equilibrium of the S = 1/2 mean field at 300 K
    temp_maps = []
    for backend, options in (('scipy', {}), ('numba', {}), ('numba', {'max_step': 2e-16})):
        h = Heat(S, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                 save_data=False, disp_messages=False, progress_bar=False)
        h.heat_diffusion = True
        h.backend = backend
        h.backend_options.update(options)
        h.ode_options.update({'rtol': 1e-7, 'atol': 1e-9})
        h.excitation = {'fluence': [2]*u.mJ/u.cm**2, 'delay_pump': [0]*u.ps,
                        'pulse_width': [0.1]*u.ps, 'wavelength': 800*u.nm,
                        'theta': 45*u.deg, 'multilayer_absorption': True}
        temp_maps.append(h.calc_temp_map(np.r_[-0.5:3:0.05]*u.ps, init_temp)[0])

    # the magnetization is quenched and both backends agree - the automatic
    # step is estimated at the initial temperature, where the magnetization
    # rate is slow, hence only to a few percent during the quench, a fine step
    # converges onto scipy
    assert np.min(temp_maps[1][:, :, 2]) < 0.9
    assert np.allclose(temp_maps[1], temp_maps[0], rtol=3e-2)
    assert np.allclose(temp_maps[2], temp_maps[0], rtol=1e-3)


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
def test_numba_resolves_coupling(tmp_path_factory):
    """the numba kernel must sub-step a fast electron-phonon coupling on its
    own - one Crank-Nicolson step per delay was off by two percent"""
    from udkm1Dsim.simulations.kernels import heat_numba

    atom = ud.Atom('Fe')
    metal = ud.AmorphousLayer(
        'metal', 'metal', thickness=1*u.nm, density=7000*u.kg/u.m**3, atom=atom,
        heat_capacity=['0.1*T', '455.2 + 0.112*T'],
        therm_cond=[20*u.W/(u.m*u.K), 5.72*u.W/(u.m*u.K)],
        sub_system_coupling=['-4e18*(T_0-T_1)', '4e18*(T_0-T_1)'], lin_therm_exp=[0, 1e-5],
        opt_pen_depth=25*u.nm, opt_ref_index=2.44+4.32j)
    S = ud.Structure('metal')
    S.add_sub_structure(metal, 10)

    # rho c_e / g at 300 K is 52.5 fs, a tenth of it is the step
    init_temp = 300*np.ones((10, 2))
    heat_capacities = S.get_layer_property_vector('heat_capacity', backend='numba')
    coupling = S.get_layer_property_vector('sub_system_coupling', backend='numba')
    densities = S.get_layer_property_vector('_density')
    step = heat_numba.coupling_time_step(init_temp, np.zeros(10, dtype=int), heat_capacities,
                                         coupling, densities, 2)
    assert np.isclose(step, 0.1*7000*0.1*300/4e18)

    temp_maps = []
    for backend, options in (('scipy', {}), ('numba', {}), ('numba', {'max_step': 1e-15})):
        h = Heat(S, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                 save_data=False, disp_messages=False, progress_bar=False)
        h.heat_diffusion = True
        h.intp_at_interface = 1
        h.backend = backend
        h.backend_options.update(options)
        h.ode_options.update({'rtol': 1e-7, 'atol': 1e-9})
        h.excitation = {'fluence': [3]*u.mJ/u.cm**2, 'delay_pump': [0]*u.ps,
                        'pulse_width': [0.05]*u.ps, 'wavelength': 800*u.nm,
                        'theta': 45*u.deg, 'multilayer_absorption': True}
        temp_maps.append(h.calc_temp_map(np.r_[-0.5:3:0.05]*u.ps, 300*u.K)[0])

    # the automatic step must stay close to scipy and to a very fine step
    assert np.allclose(temp_maps[1], temp_maps[0], rtol=1e-2)
    assert np.allclose(temp_maps[1], temp_maps[2], rtol=1e-2)
    # and the scheme is second order: the fine step is much closer to scipy
    assert np.max(np.abs(temp_maps[2]-temp_maps[0])/temp_maps[0]) \
        < 0.5*np.max(np.abs(temp_maps[1]-temp_maps[0])/temp_maps[0])


def test_boundary_conditions(heat):
    heat.boundary_conditions = {'top_type': 'isolator', 'bottom_type': 'isolator'}
    assert heat.boundary_conditions == {'top_type': 'isolator', 'bottom_type': 'isolator'}

    heat.boundary_conditions = {'top_type': 'temperature', 'top_value': 300*u.K,
                                'bottom_type': 'temperature', 'bottom_value': 300*u.K}
    assert heat.boundary_conditions == {'top_type': 'temperature', 'top_value': 300*u.K,
                                        'bottom_type': 'temperature', 'bottom_value': 300*u.K}

    heat.boundary_conditions = {'top_type': 'flux', 'top_value': 1*u.W/u.m**2,
                                'bottom_type': 'flux', 'bottom_value': 1*u.W/u.m**2}
    assert heat.boundary_conditions == {'top_type': 'flux', 'top_value': 1*u.W/u.m**2,
                                        'bottom_type': 'flux', 'bottom_value': 1*u.W/u.m**2}

    with pytest.raises(ValueError):
        heat.boundary_conditions = {'top_type': 'test'}
    with pytest.raises(ValueError):
        heat.boundary_conditions = {'bottom_type': 'test'}
    with pytest.raises(ValueError):
        heat.boundary_conditions = {'top_value': [1, 2]*u.W/u.m**2}
    with pytest.raises(ValueError):
        heat.boundary_conditions = {'bottom_value': [1, 2]*u.W/u.m**2}
    with pytest.raises(ValueError):
        heat.boundary_conditions = 'test'


def test_distances(heat):
    heat.distances = np.r_[0:10e-9:1e-10]*u.nm
    assert_allclose(heat.distances, np.r_[0:10e-9:1e-10]*u.nm)
