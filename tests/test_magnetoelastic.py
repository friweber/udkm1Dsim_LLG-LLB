#!/usr/bin/env python

"""Tests of the two-way magnetoelastic coupling: the vector magnetoelastic
coupling, the magnetoelastic stress, the viscosity of the lattice and the
coupled MagnetoElastic simulation."""

import numpy as np
import pytest

import udkm1Dsim as ud
from udkm1Dsim import LLB, LLG, MagnetoElastic, PhononNum, u
from udkm1Dsim.helpers import convert_polar_to_cartesian
from udkm1Dsim.simulations.kernels import (
    HAS_NUMBA,
    magnetization_scipy,
    magnetoelastic_scipy,
    phonon_scipy,
)

GAMMA = abs(magnetization_scipy.GAMMA_E)
A_UNIT = phonon_scipy.UNIT_AREA

needs_numba = pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')


# helpers


def make_layer(id, magnetic=True, thickness=1, sound_vel=4, density=9000, **overrides):
    """an amorphous layer with a sound velocity, magnetic with sensible
    defaults or non-magnetic"""
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 0, 'sub_system_coupling': 0,
             'sound_vel': sound_vel*u.nm/u.ps}
    if magnetic:
        props.update({'eff_spin': 0.5, 'curie_temp': 630*u.K, 'lamda': 0.005,
                      'mag_moment': 1*u.bohr_magneton, 'aniso_exponent': 2,
                      'anisotropy': [0, 0, 0]*u.J/u.m**3, 'exch_stiffness': 0*u.J/u.m,
                      'mag_saturation': 8e5*u.J/u.T/u.m**3, 'gilbert_damping': 0.0,
                      'magnetoelastic_coupling': 0*u.J/u.m**3})
    props.update(overrides)
    atom = ud.Atom('Fe', mag_amplitude=1, mag_phi=0*u.deg, mag_gamma=0*u.deg)
    return ud.AmorphousLayer(id, id, thickness=thickness*u.nm,
                             density=density*u.kg/u.m**3, atom=atom, **props)


def make_structure(*layers):
    S = ud.Structure('test')
    for layer, n in layers:
        S.add_sub_structure(layer, n)
    return S


def simulations(S, tmp_path, mag_cls=LLG, only_heat=False, rtol=1e-8, atol=1e-10,
                **kwargs):
    options = {'force_recalc': True, 'cache_dir': tmp_path, 'save_data': False,
               'disp_messages': False, 'progress_bar': False}
    phonon = PhononNum(S, only_heat=only_heat, **options)
    mag = mag_cls(S, **options)
    coupled = MagnetoElastic(S, phonon=phonon, magnetization=mag, **options, **kwargs)
    coupled.ode_options.update({'rtol': rtol, 'atol': atol})
    return phonon, mag, coupled


def polar(theta, phi=0.0):
    """polar magnetization vector with the angle theta to z"""
    return np.array([1.0, theta, phi])


def walz_coupling(b2):
    """coupling vector of the shear constant b2 for a (110) film,
    F = b2 eps_zz (m_z^2 - m_x^2)/(2 sqrt(2))"""
    return np.array([[-b2, 0.0, b2]])/(2*np.sqrt(2))


# layer property


def test_magnetoelastic_coupling_scalar_and_vector():
    layer = make_layer('m', magnetoelastic_coupling=2e6*u.J/u.m**3)
    assert np.allclose(layer._magnetoelastic_coupling, [[0, 0, 2e6]])
    assert layer.magnetoelastic_coupling == 2e6*u.J/u.m**3

    layer.magnetoelastic_coupling = [[1e6, 0, -1e6]]*u.J/u.m**3
    assert np.allclose(layer._magnetoelastic_coupling, [[1e6, 0, -1e6]])
    assert np.allclose(layer.magnetoelastic_coupling.to('J/m**3').magnitude, [[1e6, 0, -1e6]])
    assert layer.num_sublattices == 1

    # one scalar per sublattice
    layer.magnetoelastic_coupling = [1e6, 2e6]*u.J/u.m**3
    assert np.allclose(layer._magnetoelastic_coupling, [[0, 0, 1e6], [0, 0, 2e6]])
    assert layer.num_sublattices == 2

    with pytest.raises(ValueError):
        layer.magnetoelastic_coupling = np.ones((2, 2))*u.J/u.m**3


def test_phonon_viscosity_property():
    layer = make_layer('m', phonon_viscosity=1e-3*u.Pa*u.s)
    assert layer.phonon_viscosity == 1e-3*u.Pa*u.s
    assert make_layer('n').phonon_viscosity == 0*u.Pa*u.s


# kernels


def test_field_and_stress_derive_from_the_energy():
    """field -dF/dm/Ms and stress dF/deps of F = eps sum_k b_k m_k^2 m_ref^(k-2)"""
    rng = np.random.default_rng(1)
    S = make_structure((make_layer('m', magnetoelastic_coupling=[[3e6, -1e6, 2e6]]*u.J/u.m**3,
                                   aniso_exponent=3), 2))
    llg = LLG(S, True, disp_messages=False, save_data=False, progress_bar=False)
    params = llg.get_magnetic_parameters(np.r_[True, True])
    m = rng.normal(size=(2, 1, 3))
    ref = np.array([[0.8], [0.6]])
    eps = np.array([1e-3, -2e-3])

    def energy(m, eps):
        scale = ref**(params.aniso_exponents - 2)
        return eps[:, None]*scale*np.sum(params.magnetoelastic_couplings*m**2, axis=2)

    B = magnetization_scipy.magnetoelastic_field(m, ref, eps, params)
    h = 1e-6
    for k in range(3):
        dm = np.zeros_like(m)
        dm[..., k] = h
        dF = (energy(m + dm, eps) - energy(m - dm, eps))/(2*h)
        assert np.allclose(B[..., k], -dF/params.mag_saturations)

    sigma = magnetization_scipy.magnetoelastic_stress(m, ref, params)
    de = np.full(2, h)
    dF = (energy(m, eps + de) - energy(m, eps - de))[:, 0]/(2*h)
    assert np.allclose(sigma, dF)


def test_walz_field():
    """the coupling vector of a (110) film gives the field of Walz et al."""
    S = make_structure((make_layer('m'), 1))
    llg = LLG(S, True, disp_messages=False, save_data=False, progress_bar=False)
    b2 = -3e8
    params = llg.get_magnetic_parameters(np.r_[True])._replace(
        magnetoelastic_couplings=walz_coupling(b2)[np.newaxis])
    m = np.array([[[0.3, 0.4, np.sqrt(0.75)]]])
    eps = np.array([1e-3])
    B = magnetization_scipy.magnetoelastic_field(m, np.ones((1, 1)), eps, params)[0, 0]
    expected = -b2*eps[0]/np.sqrt(2)/params.mag_saturations[0, 0]*np.r_[-m[0, 0, 0], 0,
                                                                         m[0, 0, 2]]
    assert np.allclose(B, expected)


def test_viscous_force():
    c = np.r_[1.0, 2.0, 3.0]
    v = np.r_[0.0, 1.0, 3.0]
    F = phonon_scipy.force_from_viscosity(v, c)
    assert np.allclose(F, [1.0*1, -1.0*1 + 2.0*2, -2.0*2])
    # a rigid translation is not damped
    assert np.allclose(phonon_scipy.force_from_viscosity(np.ones(3), c), 0)
    assert np.allclose(phonon_scipy.viscous_constants([1e-3], [1e-9]), A_UNIT*1e6)


def test_magnetoelastic_force_is_the_derivative_of_the_energy():
    """F_i = -d/dx_i sum_j A sigma_j (x_{j+1} - x_j)"""
    L = 5
    idx = np.r_[1, 2, 4]
    stress = np.r_[2.0, -1.0, 7.0]
    F = magnetoelastic_scipy.magnetoelastic_force(stress, L, idx)
    sigma = np.zeros(L)
    sigma[idx] = stress
    sigma[-1] = 0  # the last layer has no strain
    expected = np.zeros(L)
    for j in range(L - 1):
        expected[j] += A_UNIT*sigma[j]
        expected[j + 1] -= A_UNIT*sigma[j]
    assert np.allclose(F, expected)


# phonons with viscosity


def phonon_pulse(S, tmp_path, backend='scipy'):
    phonon = PhononNum(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                       progress_bar=False)
    phonon.backend = backend
    phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-16})
    delays = np.r_[-1:40:0.2]*u.ps
    L = S.get_number_of_layers()
    temp_map = np.full((len(delays), L), 300.0)
    temp_map[delays > 0, :10] = 400.0
    delta = np.zeros_like(temp_map)
    delta[np.argmax(delays.magnitude > 0), :10] = 100.0
    return phonon.get_strain_map(delays, temp_map, delta)


def test_viscosity_damps_the_strain_pulse(tmp_path):
    layers = []
    for eta in (0, 2e-2):
        layers.append(make_layer('a', magnetic=False, lin_therm_exp=1e-5,
                                 phonon_viscosity=eta*u.Pa*u.s))
    free = phonon_pulse(make_structure((layers[0], 10), (make_layer('s', magnetic=False), 150)),
                        tmp_path)
    damped = phonon_pulse(make_structure((layers[1], 10), (make_layer('s', magnetic=False,
                                                                      phonon_viscosity=2e-2
                                                                      * u.Pa*u.s), 150)),
                          tmp_path)
    # the bipolar pulse travels into the substrate and is damped there
    assert np.max(np.abs(damped[-1, 50:])) < 0.8*np.max(np.abs(free[-1, 50:]))
    # the static expansion of the heated layers is not affected
    assert np.allclose(damped[-1, 2:8], free[-1, 2:8], rtol=0.05)


@needs_numba
def test_viscosity_backends_agree(tmp_path):
    a = make_layer('a', magnetic=False, lin_therm_exp=1e-5, phonon_viscosity=1e-2*u.Pa*u.s)
    s = make_layer('s', magnetic=False, phonon_viscosity=1e-2*u.Pa*u.s)
    S = make_structure((a, 10), (s, 60))
    ref = phonon_pulse(S, tmp_path, 'scipy')
    res = phonon_pulse(S, tmp_path, 'numba')
    assert np.allclose(res, ref, atol=1e-6*np.max(np.abs(ref)))


@needs_numba
def test_vector_coupling_backends_agree(tmp_path):
    b = [[1e7, -2e7, 3e7]]*u.J/u.m**3
    S = make_structure((make_layer('m', magnetoelastic_coupling=b, gilbert_damping=0.05,
                                   anisotropy=[0, 0, 1e5]*u.J/u.m**3), 4))
    delays = np.r_[0:20:0.2]*u.ps
    M = len(delays)
    strain_map = 0.01*np.sin(np.linspace(0, 3*np.pi, M))[:, None]*np.ones((1, 4))
    results = []
    for backend in ('scipy', 'numba'):
        llg = LLG(S, True, cache_dir=tmp_path, save_data=False, disp_messages=False,
                  progress_bar=False)
        llg.backend = backend
        llg.ode_options.update({'rtol': 1e-8, 'atol': 1e-10})
        results.append(convert_polar_to_cartesian(llg.get_magnetization_map(
            delays, init_mag=polar(np.pi/3), H_ext=np.r_[0.1, 0, 0.3], strain_map=strain_map,
            mag_norm_map=np.ones((M, 4)))))
    assert np.allclose(results[0], results[1], atol=1e-5)


# coupled simulation


def heated_film(b=walz_coupling(-2e8)):
    film = make_layer('m', magnetoelastic_coupling=b*u.J/u.m**3, lin_therm_exp=1e-5,
                      anisotropy=[0, 0, 2e5]*u.J/u.m**3, gilbert_damping=0.1)
    sub = make_layer('s', magnetic=False)
    return make_structure((film, 10), (sub, 100))


def heat_inputs(S, delays):
    L = S.get_number_of_layers()
    temp_map = np.full((len(delays), L), 300.0)
    on = delays.magnitude > 0
    temp_map[on, :10] = 300 + 50*np.exp(-np.arange(10)/5)
    delta = np.zeros_like(temp_map)
    delta[np.argmax(on)] = temp_map[np.argmax(on)] - 300
    return temp_map, delta


def test_coupled_inputs(tmp_path):
    S = heated_film()
    phonon, llg, coupled = simulations(S, tmp_path)
    delays = np.r_[0:1:0.1]*u.ps
    temp_map, delta = heat_inputs(S, delays)
    with pytest.raises(ValueError):
        coupled.calc_maps(delays, temp_map, delta, strain_map=np.zeros_like(temp_map))
    with pytest.raises(TypeError):
        MagnetoElastic(S, True, phonon=llg, magnetization=llg)
    with pytest.raises(ValueError):
        MagnetoElastic(S, True, phonon=PhononNum(make_structure((make_layer('x'), 1)), True),
                       magnetization=llg)


def test_one_way_limit(tmp_path):
    """without back action the coupled simulation equals the strain map of
    PhononNum fed into the LLG"""
    S = heated_film()
    phonon, llg, coupled = simulations(S, tmp_path, back_action=False)
    phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-14})
    llg.ode_options.update({'rtol': 1e-8, 'atol': 1e-10})
    delays = np.r_[-1:30:0.05]*u.ps
    temp_map, delta = heat_inputs(S, delays)
    kwargs = {'init_mag': polar(np.pi/4), 'H_ext': np.r_[0, 0, 0.2]}

    strain, mag, _, stress = coupled.get_maps(delays, temp_map, delta, **kwargs)
    ref_strain = phonon.get_strain_map(delays, temp_map, delta)
    ref_mag = llg.get_magnetization_map(delays, temp_map=temp_map, strain_map=ref_strain,
                                        **kwargs)
    assert np.max(np.abs(ref_strain)) > 1e-5
    assert np.allclose(strain, ref_strain, atol=1e-3*np.max(np.abs(ref_strain)))
    # the strain map is interpolated linearly between the delays for the LLG,
    # which is a second-order error in the delay step
    assert np.allclose(convert_polar_to_cartesian(mag), convert_polar_to_cartesian(ref_mag),
                       atol=2e-5)
    assert np.all(stress == 0)


def test_no_coupling_limit(tmp_path):
    """without magnetoelastic coupling the back action vanishes"""
    S = heated_film(b=np.zeros((1, 3)))
    phonon, llg, coupled = simulations(S, tmp_path)
    phonon.ode_options.update({'rtol': 1e-8, 'atol': 1e-14})
    delays = np.r_[-1:20:0.1]*u.ps
    temp_map, delta = heat_inputs(S, delays)
    strain, _, _, stress = coupled.get_maps(delays, temp_map, delta, init_mag=polar(np.pi/4))
    ref_strain = phonon.get_strain_map(delays, temp_map, delta)
    assert np.allclose(strain, ref_strain, atol=1e-3*np.max(np.abs(ref_strain)))
    assert np.allclose(stress, 0)


@pytest.mark.parametrize('only_heat', [False, True])
def test_static_magnetostriction(only_heat, tmp_path):
    """a drop of the magnetization norm m0 -> m1 along z releases the
    magnetostriction: after the strain front has left the film its strain
    is -b (m1^2 - m0^2)/C with C = rho v^2 - and immediately so for the
    quasi-static lattice"""
    b = 5e8
    rho, v = 9000, 4e3
    film = make_layer('m', magnetoelastic_coupling=b*u.J/u.m**3)
    S = make_structure((film, 10), (make_layer('s', magnetic=False), 200))
    _, _, coupled = simulations(S, tmp_path, only_heat=only_heat)
    delays = np.r_[-1:30:0.1]*u.ps
    M, L = len(delays), S.get_number_of_layers()
    t = delays.magnitude
    m1 = 0.5
    norm = np.where(t > 0, 1 - (1 - m1)*(1 - np.exp(-t/0.5)), 1.0)
    norm_map = norm[:, None]*np.ones((1, L))
    temp_map = np.full((M, L), 300.0)
    strain, mag, _, stress = coupled.get_maps(delays, temp_map, np.zeros_like(temp_map),
                                              mag_norm_map=norm_map, init_mag=polar(0))
    # the magnetization stays along z
    assert np.allclose(convert_polar_to_cartesian(mag)[:, :10, 2], norm_map[:, :10])
    expected = -b*(m1**2 - 1)/(rho*v**2)
    assert np.allclose(stress[-1, :10], b*(m1**2 - 1), rtol=1e-6)
    # the last layer of the film launches the front into the substrate
    assert np.allclose(strain[-1, :9], expected, rtol=0.02)
    if only_heat:
        assert np.allclose(strain[:, :10], -stress[:, :10]/(rho*v**2))
        assert np.all(strain[:, 10:] == 0)
    else:
        # a bipolar pulse of about half the amplitude travels into the
        # substrate, with some dispersion of the discrete chain
        assert 0.4*expected < np.max(strain[-1, 10:]) < 0.75*expected
        assert -0.75*expected < np.min(strain[-1, 10:]) < -0.4*expected


def coupled_energy(S, result, delays, coupled, H_ext, init_m):
    """elastic, kinetic and magnetic energy per unit area [J] of the chain
    and of the magnetic layers with Zeeman, anisotropy and magnetoelastic
    energy density relative to the initial magnetization"""
    L = S.get_number_of_layers()
    k = np.reshape(S.get_layer_property_vector('spring_const'), (L, -1))[:, 0]
    m = S.get_layer_property_vector('_mass_unit_area')
    d = S.get_layer_property_vector('_thickness')
    eps = result['strain_map']
    v = result['velocities']
    E_el = 0.5*np.sum(k[None, :-1]*(eps[:, :-1]*d[None, :-1])**2, axis=1)
    E_kin = 0.5*np.sum(m[None, :]*v**2, axis=1)
    params = coupled.magnetization.get_magnetic_parameters(
        np.ones(L, dtype=bool) & (S.get_layer_property_vector('_curie_temp') > 0))
    idx = np.flatnonzero(S.get_layer_property_vector('_curie_temp') > 0)
    mc = convert_polar_to_cartesian(result['sublattice_map'])[:, idx, 0, :]
    Ms = params.mag_saturations[:, 0]
    K = params.anisotropies[:, 0, :]
    bvec = params.magnetoelastic_couplings[:, 0, :]
    f = (-Ms[None, :]*np.einsum('mnk,k->mn', mc, H_ext)
         - np.einsum('nk,mnk->mn', K, mc**2)
         + eps[:, idx]*np.einsum('nk,mnk->mn', bvec, mc**2 - init_m[None, None, :]**2))
    E_mag = A_UNIT*np.sum(f*d[None, idx], axis=1)
    return E_el + E_kin, E_mag


def test_energy_conservation(tmp_path):
    """without any damping the coupled dynamics conserve the total energy,
    which proves that field and stress are consistent, while energy flows
    from the magnetization into the lattice"""
    b = walz_coupling(-1e9)
    film = make_layer('m', magnetoelastic_coupling=b*u.J/u.m**3,
                      anisotropy=[0, 0, 3e5]*u.J/u.m**3)
    S = make_structure((film, 5), (make_layer('s', magnetic=False), 40))
    _, _, coupled = simulations(S, tmp_path, rtol=1e-10, atol=1e-12)
    delays = np.r_[0:20:0.05]*u.ps
    M, L = len(delays), S.get_number_of_layers()
    H_ext = np.r_[0.3, 0, 0.5]
    theta = np.pi/3
    init_m = np.r_[np.sin(theta), 0, np.cos(theta)]
    result = coupled.calc_maps(delays, np.full((M, L), 300.0), np.zeros((M, L)),
                               init_mag=polar(theta), H_ext=H_ext,
                               mag_norm_map=np.ones((M, L)))
    E_lat, E_mag = coupled_energy(S, result, delays, coupled, H_ext, init_m)
    E = E_lat + E_mag
    # a sizeable energy transfer ...
    assert np.max(E_lat) > 1e-3*abs(E_mag[0])
    assert np.max(E_lat) > 0.01*np.ptp(E_mag)
    # ... that conserves the total energy
    assert np.max(np.abs(E - E[0])) < 1e-4*np.max(E_lat)


def precession(b2, tmp_path, back_action=True, viscosity=0.0, delays=np.r_[0:60:0.05]*u.ps,
               film_layers=10, sub_layers=400):
    """free precession of an undamped film with an easy axis along z, tilted
    by an in-plane field to sin(theta) = Ms H/(2K) = 0.8, after a small kick"""
    K, H = 2e6, 4.0
    film = make_layer('m', magnetoelastic_coupling=walz_coupling(b2)*u.J/u.m**3,
                      anisotropy=[0, 0, K]*u.J/u.m**3, phonon_viscosity=viscosity*u.Pa*u.s)
    sub = make_layer('s', magnetic=False, phonon_viscosity=viscosity*u.Pa*u.s)
    S = make_structure((film, film_layers), (sub, sub_layers))
    _, _, coupled = simulations(S, tmp_path, rtol=1e-9, atol=1e-11, back_action=back_action)
    M, L = len(delays), S.get_number_of_layers()
    theta = np.arcsin(8e5*H/(2*K)) - 0.05
    H_ext = np.r_[H, 0, 0]
    result = coupled.calc_maps(delays, np.full((M, L), 300.0), np.zeros((M, L)),
                               init_mag=polar(theta), H_ext=H_ext, mag_norm_map=np.ones((M, L)))
    E_lat, E_mag = coupled_energy(S, result, delays, coupled, H_ext,
                                  np.r_[np.sin(theta), 0, np.cos(theta)])
    my = convert_polar_to_cartesian(result['magnetization_map'])[:, :film_layers, 1]
    return result, np.mean(my, axis=1), E_lat


def decay_rate(signal, delays):
    """exponential decay rate of the maxima of an oscillation"""
    t = delays.to('s').magnitude
    maxima = np.flatnonzero((signal[1:-1] > signal[:-2]) & (signal[1:-1] > signal[2:])) + 1
    assert len(maxima) >= 3
    return -np.polyfit(t[maxima], np.log(signal[maxima]), 1)[0]


def test_magnetoelastic_damping(tmp_path):
    """Suhl's direct magnetoelastic damping: the precession of an undamped
    film decays by radiating sound into the substrate only with the back
    action, faster with the viscosity of the lattice"""
    delays = np.r_[0:60:0.05]*u.ps
    result, my, _ = precession(-4e8, tmp_path, back_action=False)
    rate_off = decay_rate(my, delays)
    result, my, _ = precession(-4e8, tmp_path)
    rate_on = decay_rate(my, delays)
    _, my, _ = precession(-4e8, tmp_path, viscosity=0.05)
    rate_visc = decay_rate(my, delays)
    # the precession emits a strain wave into the substrate
    assert np.max(np.abs(result['strain_map'][:, 60:])) > 1e-5
    # an effective Gilbert damping rate/omega of a few percent
    assert rate_on > 1e10
    assert abs(rate_off) < 1e-3*rate_on
    assert rate_visc > 1.5*rate_on


def test_magnetoelastic_damping_scales_with_coupling_squared(tmp_path):
    """in the linear regime the energy that the precession hands to the
    lattice - and hence the magnetoelastic damping - scales with the square
    of the coupling (Suhl 1998)"""
    delays = np.r_[0:5:0.05]*u.ps
    _, _, E_1 = precession(-1e7, tmp_path, delays=delays, film_layers=5, sub_layers=60)
    _, _, E_2 = precession(-2e7, tmp_path, delays=delays, film_layers=5, sub_layers=60)
    assert E_1[-1] > 0
    assert np.isclose(E_2[-1]/E_1[-1], 4, rtol=0.01)


@pytest.mark.parametrize('b', [3e8, -3e8])
def test_coupled_llb(b, tmp_path):
    """the demagnetization of the LLB releases magnetostrictive stress, which
    the quasi-static lattice follows instantaneously"""
    rho, v = 9000, 4e3
    film = make_layer('m', magnetoelastic_coupling=b*u.J/u.m**3, lamda=0.05)
    S = make_structure((film, 5), (make_layer('s', magnetic=False), 20))
    _, llb, coupled = simulations(S, tmp_path, mag_cls=LLB, only_heat=True)
    llb.ode_options.update({'rtol': 1e-8, 'atol': 1e-10})
    delays = np.r_[-1:5:0.05]*u.ps
    M, L = len(delays), S.get_number_of_layers()
    temp_map = np.full((M, L), 300.0)
    temp_map[delays.magnitude > 0, :5] = 550.0
    strain, mag, _, stress = coupled.get_maps(delays, temp_map, np.zeros_like(temp_map),
                                              init_mag=polar(0))
    norm = mag[:, :5, 0]
    assert norm[-1, 0] < 0.9*norm[0, 0]
    assert np.allclose(stress[:, :5], b*(norm**2 - norm[:1]**2), rtol=1e-6, atol=1e-6)
    assert np.allclose(strain[:, :5], -stress[:, :5]/(rho*v**2))
    # the strain of the released magnetostriction acts back as a field
    # 2 b^2 (m^2 - m0^2)/(C Ms) m along m, which enhances the demagnetization
    # for either sign of b
    ref = llb.get_magnetization_map(delays, temp_map=temp_map, init_mag=polar(0))
    assert np.min(ref[:, :5, 0] - norm) > -1e-6
    assert 1e-3 < np.max(ref[:, :5, 0] - norm) < 1e-2
