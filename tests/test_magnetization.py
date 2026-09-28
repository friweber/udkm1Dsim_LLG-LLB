#!/usr/bin/env python

import warnings

import numpy as np
import pytest

import udkm1Dsim as ud
from udkm1Dsim import LLB, LLG, Magnetization, iLLG, u
from udkm1Dsim.helpers import convert_polar_to_cartesian
from udkm1Dsim.simulations.kernels import HAS_NUMBA, magnetization_scipy, mean_field

GAMMA = abs(magnetization_scipy.GAMMA_E)
MU_B = 9.2740100783e-24

needs_numba = pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
backends = ['scipy', pytest.param('numba', marks=needs_numba)]
# the fixed-step runs of the exchange relaxation are cheap in numba but slow
# in pure python
FAST_BACKEND = 'numba' if HAS_NUMBA else 'scipy'


# fixtures


@pytest.fixture(scope='module')
def magnetization(structure, tmp_path_factory):
    return Magnetization(structure, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
                         save_data=True, disp_messages=True, progress_bar=True,
                         )


@pytest.fixture(scope='module')
def llb(structure_amorph, tmp_path_factory):
    return LLB(structure_amorph, force_recalc=True, cache_dir=tmp_path_factory.mktemp('cache'),
               save_data=True, disp_messages=True, progress_bar=True,
               )


@pytest.fixture(scope='module')
def delays():
    return np.r_[-1:10:1]*u.ps


@pytest.fixture(scope='module')
def distances(structure_amorph):
    dists, _, _ = structure_amorph.get_distances_of_layers()
    return dists


@pytest.fixture(scope='module')
def temp_map(delays, distances):
    return 50*np.ones([len(delays), len(distances), 1])


# helpers for the physics tests


def make_layer(id, **overrides):
    """a magnetic amorphous layer with sensible defaults"""
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 0, 'sub_system_coupling': 0,
             'eff_spin': 0.5, 'curie_temp': 630*u.K, 'lamda': 0.005,
             'mag_moment': 0.393*u.bohr_magneton, 'aniso_exponent': 2,
             'anisotropy': [0, 0, 0]*u.J/u.m**3, 'exch_stiffness': 0*u.J/u.m,
             'mag_saturation': 5e5*u.J/u.T/u.m**3, 'gilbert_damping': 0.0,
             'inertial_time': 0*u.fs, 'magnetoelastic_coupling': 0*u.J/u.m**3}
    props.update(overrides)
    atom = ud.Atom('Fe', mag_amplitude=1, mag_phi=90*u.deg, mag_gamma=0*u.deg)
    return ud.AmorphousLayer(id, id, thickness=1*u.nm, density=7000*u.kg/u.m**3, atom=atom,
                             **props)


def make_structure(*layers):
    S = ud.Structure('test')
    for layer, n in layers:
        S.add_sub_structure(layer, n)
    return S


def simulation(cls, S, backend, tmp_path, **options):
    sim = cls(S, force_recalc=True, cache_dir=tmp_path, save_data=False, disp_messages=False,
              progress_bar=False)
    sim.backend = backend
    sim.ode_options.update({'rtol': 1e-8, 'atol': 1e-10})
    sim.ode_options.update(options)
    return sim


# polar coordinates of a unit vector along x
ALONG_X = np.array([1.0, np.pi/2, 0.0])


# GdFeCo-like mean-field exchange matrix [J], row a holds the couplings of the
# field on sublattice a: (TM, RE) with x = 0.25 RE and z = 12 (Atxitia 2012)
J_FERRI = np.array([[4.05e-20, -3.27e-21], [-9.81e-21, 3.78e-21]])


def make_ferri_layer(id, exchange_scale=1.0, **overrides):
    """a two-sublattice layer, the constituents of the mixed atom start
    antiparallel along +x (TM) and -x (RE)

    The physical exchange gives inter-sublattice fields above 100 T, whose
    exchange mode forces sub-femtosecond steps on the explicit integrators.
    The LLG tests, which do not need the ordering temperature, scale the
    exchange down."""
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 0, 'sub_system_coupling': 0,
             'eff_spin': [1.5, 3.5], 'lamda': [0.05, 0.05],
             'mag_moment': [2.217, 7.63]*u.bohr_magneton, 'aniso_exponent': 2,
             'anisotropy': [0, 0, 0]*u.J/u.m**3, 'exch_stiffness': 0*u.J/u.m,
             'mag_saturation': [1e6, 4e5]*u.J/u.T/u.m**3, 'gilbert_damping': [0.0, 0.0],
             'inertial_time': [0, 0]*u.fs, 'magnetoelastic_coupling': [0, 0]*u.J/u.m**3,
             'mf_exch_coupling': exchange_scale*J_FERRI*u.J}
    props.update(overrides)
    tm = ud.Atom('Fe', mag_amplitude=1, mag_phi=90*u.deg, mag_gamma=0*u.deg)
    re = ud.Atom('Gd', mag_amplitude=1, mag_phi=90*u.deg, mag_gamma=180*u.deg)
    mixed = ud.AtomMixed('GdFe')
    mixed.add_atom(tm, 0.75)
    mixed.add_atom(re, 0.25)
    return ud.AmorphousLayer(id, id, thickness=1*u.nm, density=8000*u.kg/u.m**3, atom=mixed,
                             **props)


def make_raposo_layer(exch_relax_rate=0.013, anisotropy=(1.87e6, 0.62e6)):
    """the classical Gd0.25(FeCo)0.75 layer of Raposo et al. (Supplemental
    SN2): the printed exchange energies are the atomistic ones, the mean-field
    matrix is J0_ij = z x_j J_(i-j), which gives the ordering temperature of
    603 K; infinite effective spins select the classical (Langevin) LLB"""
    x = np.r_[0.75, 0.25]
    z = 12
    J_TM, J_RE, J_TMRE = 2.59e-21, 1.35e-21, -1.13e-21
    J = np.array([[z*x[0]*J_TM, z*x[1]*J_TMRE], [z*x[0]*J_TMRE, z*x[1]*J_RE]])
    mu = np.r_[1.92, 7.63]
    v_atom = 0.74*(0.35e-9)**3
    Ms = x*mu*MU_B/v_atom
    tm = ud.Atom('Fe', mag_amplitude=1, mag_phi=0*u.deg, mag_gamma=0*u.deg)  # +z
    re = ud.Atom('Gd', mag_amplitude=1, mag_phi=180*u.deg, mag_gamma=0*u.deg)  # -z
    mixed = ud.AtomMixed('GdFeCo')
    mixed.add_atom(tm, x[0])
    mixed.add_atom(re, x[1])
    props = {'heat_capacity': 1, 'therm_cond': 0, 'lin_therm_exp': 0, 'sub_system_coupling': 0,
             'eff_spin': [np.inf, np.inf], 'lamda': [0.02, 0.02],
             'mag_moment': mu*u.bohr_magneton, 'aniso_exponent': 2,
             'anisotropy': [[0, 0, anisotropy[0]], [0, 0, anisotropy[1]]]*u.J/u.m**3,
             'exch_stiffness': 0*u.J/u.m, 'mag_saturation': Ms*u.J/u.T/u.m**3,
             'gilbert_damping': [0.0, 0.0], 'inertial_time': [0, 0]*u.fs,
             'magnetoelastic_coupling': [0, 0]*u.J/u.m**3, 'mf_exch_coupling': J*u.J,
             'exch_relax_rate': exch_relax_rate}
    return ud.AmorphousLayer('GdFeCo', 'GdFeCo', thickness=1*u.nm, density=8000*u.kg/u.m**3,
                             atom=mixed, **props)


def raposo_electron_temperature(Q, times):
    """electron temperature of the two-temperature model of Raposo et al.
    (main text Eqs. 2-3) for a uniform excitation, integrated with RK4 at
    1 fs and sampled at the given times [s]"""
    gamma_e, C_l, g_el = 1.8e5/300.0, 3.8e6, 7e17
    tau_D, T_R, tau_L, t_0 = 10e-12, 300.0, 50e-15, 1e-12

    def rhs(t, Te, Tl):
        P = Q*np.exp(-4*np.log(2)*(t - t_0)**2/tau_L**2)
        Ce = gamma_e*Te
        return (-g_el*(Te - Tl) + P - Ce*(Te - T_R)/tau_D)/Ce, -g_el*(Tl - Te)/C_l

    Te, Tl = T_R, T_R
    out = np.empty(len(times))
    out[0] = Te
    t = times[0]
    dt = 1e-15
    for k in range(1, len(times)):
        while t < times[k] - 1e-18:
            h = min(dt, times[k] - t)
            a1, b1 = rhs(t, Te, Tl)
            a2, b2 = rhs(t + 0.5*h, Te + 0.5*h*a1, Tl + 0.5*h*b1)
            a3, b3 = rhs(t + 0.5*h, Te + 0.5*h*a2, Tl + 0.5*h*b2)
            a4, b4 = rhs(t + h, Te + h*a3, Tl + h*b3)
            Te += h/6*(a1 + 2*a2 + 2*a3 + a4)
            Tl += h/6*(b1 + 2*b2 + 2*b3 + b4)
            t += h
        out[k] = Te
    return out


# tests


# Magnetization


def test_magnetization_str(magnetization):
    magnetization.__str__()


def test_magnetization_get_hash(magnetization, delays, temp_map):
    magnetization.get_hash(delays=delays, temp_map=temp_map)


def test_magnetization_check_initial_magnetization(magnetization):
    # must fail as UnitCells are not yet supported, see #129
    with pytest.raises(TypeError):
        magnetization.check_initial_magnetization([])


def test_backend(llb):
    assert llb.backend == 'scipy'

    with pytest.raises(ValueError):
        llb.backend = 'matlab'

    llb.backend = 'numba'
    if HAS_NUMBA:
        assert llb.backend == 'numba'
    else:
        # without numba being installed the backend falls back to scipy
        assert llb.backend == 'scipy'

    llb.backend = 'scipy'
    assert llb.backend == 'scipy'


def test_hash_distinguishes_models_and_maps(structure_amorph, delays, temp_map, tmp_path):
    """the cache must not hand an LLB result to an LLG and vice versa, and a
    strain map, norm map or model option must change the hash"""
    llb = LLB(structure_amorph, True, cache_dir=tmp_path, save_data=False, disp_messages=False)
    llg = LLG(structure_amorph, True, cache_dir=tmp_path, save_data=False, disp_messages=False)
    assert llb.get_hash(delays=delays, temp_map=temp_map) \
        != llg.get_hash(delays=delays, temp_map=temp_map)
    strain_map = np.zeros(temp_map.shape[0:2])
    assert llb.get_hash(delays=delays, temp_map=temp_map) \
        != llb.get_hash(delays=delays, temp_map=temp_map, strain_map=strain_map)
    assert llb.get_hash(delays=delays, temp_map=temp_map) \
        != llb.get_hash(delays=delays, temp_map=temp_map, exchange_relaxation=True)
    assert llg.get_hash(delays=delays, mag_norm_map=strain_map) \
        != llg.get_hash(delays=delays, mag_norm_map=strain_map+1)
    # the backend is not part of the hash
    llb.backend = 'numba'
    assert llb.get_hash(delays=delays, temp_map=temp_map) \
        == LLB(structure_amorph, True, cache_dir=tmp_path, save_data=False,
               disp_messages=False).get_hash(delays=delays, temp_map=temp_map)


# LLB API


def test_llb_str(llb):
    llb.__str__()


def test_llb_check_initial_magnetization(llb, distances):
    llb.check_initial_magnetization(np.array([0, 0, 0]), distances=distances)
    llb.check_initial_magnetization(np.zeros([len(distances), 3]), distances=distances)
    with pytest.raises(ValueError):
        llb.check_initial_magnetization(np.zeros([3, len(distances)]),
                                        distances=distances)


def test_llb_get_magnetization(llb, temp_map, delays):
    llb.get_magnetization_map(delays, temp_map=temp_map)
    llb.force_recalc = False
    llb.get_magnetization_map(delays, temp_map=temp_map)
    llb.force_recalc = True


def test_llb_input_validation(llb, temp_map, delays, distances):
    with pytest.raises(TypeError):
        llb.get_magnetization_map(delays, temp_map=list(temp_map))
    with pytest.raises(ValueError):
        llb.get_magnetization_map(delays, temp_map=temp_map, H_ext=np.zeros(2))
    with pytest.raises(ValueError):
        llb.get_magnetization_map(delays, temp_map=temp_map, init_mag=np.zeros((2, 3)))
    with pytest.raises(ValueError):
        llb.get_magnetization_map(delays, temp_map=temp_map[:, 0:3, :])
    # an Nx3 initial magnetization and a per-delay external field are valid
    init_mag = np.tile(ALONG_X, (len(distances), 1))
    H_ext = np.tile(np.r_[0, 0, 1.0], (len(delays), 1))
    llb.get_magnetization_map(delays, temp_map=temp_map, init_mag=init_mag, H_ext=H_ext)


def test_mean_field_mag_map(llb, temp_map):
    """the mean-field magnetization is 1 at T = 0, 0 above T_C and solves the
    self-consistent equation in between"""
    mf = llb.calc_mean_field_mag_map(temp_map[:, :, 0])
    assert mf.shape == temp_map.shape[0:2]
    assert np.all(mf[:, 0:20] > 0)
    assert np.allclose(mf, mf[0, 0])
    layer = llb.S.get_unique_layers()[1][0]
    Tc = layer._curie_temp
    temps = np.r_[0, 0.5*Tc, 0.999*Tc, Tc, 2*Tc]
    mf = llb.calc_mean_field_mag_map(np.tile(temps[:, np.newaxis], (1, 20)))
    assert np.allclose(mf[0], 1)
    assert np.all(mf[1] > mf[2])
    assert mf[2, 0] > 0
    assert np.allclose(mf[3:], 0)
    # the quantum equilibrium curve of the layer's effective spin
    reference = mean_field.mean_field_magnetization(temps/Tc, layer.eff_spin)
    assert np.allclose(mf[:, 0], reference, atol=2e-3)


# LLG physics


@pytest.mark.parametrize('backend', backends)
def test_llg_larmor_precession(backend, tmp_path):
    """an undamped macrospin precesses at the Larmor frequency"""
    S = make_structure((make_layer('m'), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:20:0.05]*u.ps
    H = 1.0
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=np.r_[0, 0, H])
    m = convert_polar_to_cartesian(mag_map)[:, 0, :]
    t = delays.to('s').magnitude
    omega = GAMMA*H
    assert np.allclose(m[:, 0], np.cos(omega*t), atol=1e-3)
    assert np.allclose(m[:, 1], np.sin(omega*t), atol=1e-3)
    assert np.allclose(m[:, 2], 0, atol=1e-6)
    assert np.allclose(mag_map[:, 0, 0], 1, atol=1e-6)


@pytest.mark.parametrize('backend', backends)
def test_llg_damping(backend, tmp_path):
    """the polar angle of a damped macrospin relaxes as
    tan(theta/2) = tan(theta_0/2) exp(-alpha gamma' H t)"""
    alpha = 0.1
    S = make_structure((make_layer('m', gilbert_damping=alpha), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:200:1]*u.ps
    H = 1.0
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=np.r_[0, 0, H])
    m = convert_polar_to_cartesian(mag_map)[:, 0, :]
    t = delays.to('s').magnitude
    rate = alpha*GAMMA/(1 + alpha**2)*H
    theta = 2*np.arctan(np.tan(np.pi/4)*np.exp(-rate*t))
    assert np.allclose(m[:, 2], np.cos(theta), atol=1e-3)


@pytest.mark.parametrize('backend', backends)
def test_llg_norm_map(backend, tmp_path):
    """the given magnetization norm is imprinted on the result and the
    temperature-based fallback uses the mean-field model"""
    S = make_structure((make_layer('m'), 2))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:5:1]*u.ps
    norm = np.linspace(1, 0.2, len(delays))[:, np.newaxis]*np.ones((1, 2))
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, mag_norm_map=norm)
    assert np.allclose(mag_map[:, :, 0], norm)

    temp_map = 300*np.ones((len(delays), 2, 1))
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, temp_map=temp_map)
    mf = llg.calc_mean_field_mag_map(temp_map[:, :, 0])
    assert np.allclose(mag_map[:, :, 0], mf)

    # one sub-system of the temperature map holds the norm directly
    llg.norm_sub_system = 1
    temp_map = np.ones((len(delays), 2, 2))
    temp_map[:, :, 0] = 300
    temp_map[:, :, 1] = 0.7
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, temp_map=temp_map)
    assert np.allclose(mag_map[:, :, 0], 0.7)


@pytest.mark.parametrize('backend', backends)
def test_llg_exchange_aligns_neighbours(backend, tmp_path):
    """ferromagnetic exchange pulls two misaligned layers into alignment"""
    A = 1e-11*u.J/u.m
    S = make_structure((make_layer('a', exch_stiffness=A, gilbert_damping=0.5), 1),
                       (make_layer('b', exch_stiffness=A, gilbert_damping=0.5), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:50:0.5]*u.ps
    init_mag = np.array([[1, np.pi/2, 0], [1, 0, 0]])  # along x and along z
    mag_map = llg.get_magnetization_map(delays, init_mag=init_mag)
    m = convert_polar_to_cartesian(mag_map)
    angle = np.arccos(np.clip(np.sum(m[:, 0, :]*m[:, 1, :], axis=1), -1, 1))
    assert np.isclose(angle[0], np.pi/2)
    # monotonic decay up to the precision of arccos close to one
    assert np.all(np.diff(angle) <= 1e-6)
    assert angle[-1] < 1e-3


def test_interlayer_exchange_field_components(tmp_path):
    """the exchange field of two layers is component-wise the scaled
    difference of the neighbouring magnetizations"""
    A = 1e-11
    S = make_structure((make_layer('a', exch_stiffness=A*u.J/u.m), 3))
    llg = simulation(LLG, S, 'scipy', tmp_path)
    params = llg.get_magnetic_parameters(np.ones(3, dtype=bool))
    m = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])[:, np.newaxis, :]
    B = magnetization_scipy.interlayer_exchange_field(m, params)
    es = 2/(params.mag_saturations[:, 0]*params.thicknesses**2)
    assert np.allclose(B[0, 0], es[0]*A*(m[1, 0] - m[0, 0]))
    assert np.allclose(B[1, 0], es[1]*A*((m[0, 0] - m[1, 0]) + (m[2, 0] - m[1, 0])))
    assert np.allclose(B[2, 0], es[2]*A*(m[1, 0] - m[2, 0]))


def test_no_exchange_across_spacer(tmp_path):
    """magnetic layers separated by a non-magnetic spacer are not coupled"""
    A = 1e-11*u.J/u.m
    spacer = make_layer('s', mag_saturation=0*u.J/u.T/u.m**3, curie_temp=0*u.K)
    S = make_structure((make_layer('a', exch_stiffness=A), 1), (spacer, 1),
                       (make_layer('b', exch_stiffness=A), 1))
    llg = simulation(LLG, S, 'scipy', tmp_path)
    params = llg.get_magnetic_parameters(np.r_[True, False, True])
    assert np.allclose(params.exch_stiffnesses, 0)
    llg.S = make_structure((make_layer('a', exch_stiffness=A), 2))
    params = llg.get_magnetic_parameters(np.r_[True, True])
    assert np.allclose(params.exch_stiffnesses, [[0, 1e-11], [1e-11, 0]])


@pytest.mark.parametrize('backend', backends)
def test_llg_magnetoelastic_equilibrium(backend, tmp_path):
    """an in-plane easy axis, an out-of-plane field and the magnetoelastic
    field of a static strain cant the magnetization by
    sin(theta) = Ms H / (2 (K + B1 eps))"""
    Ms = 5e5
    K = 5e5
    B1 = -1e6
    eps = 0.1
    H = 0.5
    S = make_structure((make_layer('m', anisotropy=[K, 0, 0]*u.J/u.m**3, gilbert_damping=1.0,
                                   magnetoelastic_coupling=B1*u.J/u.m**3,
                                   mag_saturation=Ms*u.J/u.T/u.m**3), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:200:2]*u.ps

    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=np.r_[0, 0, H])
    m = convert_polar_to_cartesian(mag_map)[-1, 0, :]
    assert np.isclose(m[2], Ms*H/(2*K), atol=1e-4)

    strain_map = eps*np.ones((len(delays), 1))
    mag_map = llg.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=np.r_[0, 0, H],
                                        strain_map=strain_map)
    m = convert_polar_to_cartesian(mag_map)[-1, 0, :]
    assert np.isclose(m[2], Ms*H/(2*(K + B1*eps)), atol=1e-4)


# iLLG physics


def test_illg_requires_damping_and_inertia(tmp_path):
    S = make_structure((make_layer('m', gilbert_damping=0.1), 1))
    illg = simulation(iLLG, S, 'scipy', tmp_path)
    with pytest.raises(ValueError):
        illg.get_magnetization_map(np.r_[0:2:1]*u.ps, init_mag=ALONG_X)


@pytest.mark.parametrize('backend', backends)
def test_illg_reduces_to_llg(backend, tmp_path):
    """for a small inertial relaxation time the iLLG follows the LLG - the
    nutation at 1/(alpha tau) makes the problem stiff for the explicit
    integrators, hence the short delay range"""
    alpha = 0.1
    S = make_structure((make_layer('m', gilbert_damping=alpha, inertial_time=10*u.fs), 1))
    delays = np.r_[0:2:0.02]*u.ps
    H_ext = np.r_[0, 0, 1.0]
    llg = simulation(LLG, S, backend, tmp_path)
    illg = simulation(iLLG, S, backend, tmp_path)
    ref = convert_polar_to_cartesian(llg.get_magnetization_map(delays, init_mag=ALONG_X,
                                                               H_ext=H_ext))
    res = convert_polar_to_cartesian(illg.get_magnetization_map(delays, init_mag=ALONG_X,
                                                                H_ext=H_ext))
    assert np.allclose(res, ref, atol=1e-3)


@pytest.mark.parametrize('backend', backends)
def test_illg_nutation_frequency(backend, tmp_path):
    """a free macrospin with an initial velocity nutates at 1/(alpha tau)"""
    alpha = 0.1
    tau = 100e-15
    S = make_structure((make_layer('m', gilbert_damping=alpha, inertial_time=tau*u.s), 1))
    illg = simulation(iLLG, S, backend, tmp_path)
    delays = np.r_[0:250:0.5]*u.fs
    v0 = 1e9
    mag_map = illg.get_magnetization_map(delays, init_mag=ALONG_X,
                                         init_velocity=np.r_[0, v0, 0])
    m = convert_polar_to_cartesian(mag_map)[:, 0, :]
    t = delays.to('s').magnitude
    # the velocity rotates about n = x at omega = 1/(alpha tau) while decaying
    # with 1/tau, so n_z(t) oscillates at the same frequency
    n_z = m[:, 2]
    maxima = np.flatnonzero((n_z[1:-1] > n_z[:-2]) & (n_z[1:-1] > n_z[2:])) + 1
    maxima = maxima[t[maxima] < 200e-15]
    assert len(maxima) >= 2
    period = np.mean(np.diff(t[maxima]))
    assert np.isclose(period, 2*np.pi*alpha*tau, rtol=0.05)


# backends and integrators


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
@pytest.mark.parametrize('cls', [LLG, iLLG, LLB])
def test_backends_agree(cls, tmp_path):
    """both backends solve the same equations on a three-material stack"""
    props = {'gilbert_damping': 0.02, 'inertial_time': 50*u.fs,
             'exch_stiffness': 1e-12*u.J/u.m, 'aniso_exponent': 3,
             'magnetoelastic_coupling': -1e6*u.J/u.m**3}
    a = make_layer('a', anisotropy=[2e5, 0, 0]*u.J/u.m**3, curie_temp=630*u.K, eff_spin=0.5,
                   **props)
    b = make_layer('b', anisotropy=[0, 0, 3e5]*u.J/u.m**3, curie_temp=1000*u.K, eff_spin=2,
                   mag_saturation=1.4e6*u.J/u.T/u.m**3, **props)
    c = make_layer('c', anisotropy=[0, 1e5, 1e5]*u.J/u.m**3, curie_temp=800*u.K, eff_spin=1,
                   **props)
    S = make_structure((a, 3), (b, 2), (c, 3))
    # the nutation of the iLLG makes long delay ranges expensive for scipy
    delays = np.r_[0:2:0.05]*u.ps if cls is iLLG else np.r_[0:20:0.5]*u.ps
    M = len(delays)
    L = S.get_number_of_layers()
    H_ext = np.r_[0.1, 0.0, 0.5]
    strain_map = 0.01*np.sin(np.linspace(0, np.pi, M))[:, np.newaxis]*np.ones((1, L))
    temp_map = 300 + 200*np.exp(-np.linspace(0, 4, M))[:, np.newaxis]*np.ones((1, L))

    results = []
    for backend in ('scipy', 'numba'):
        sim = simulation(cls, S, backend, tmp_path)
        kwargs = {'H_ext': H_ext, 'strain_map': strain_map, 'init_mag': ALONG_X}
        if cls is LLB:
            kwargs['temp_map'] = temp_map
        else:
            kwargs['mag_norm_map'] = 1 - 0.5*np.exp(-np.linspace(0, 4, M))[:, np.newaxis] \
                * np.ones((1, L))
        results.append(convert_polar_to_cartesian(sim.get_magnetization_map(delays, **kwargs)))

    assert np.all(np.isfinite(results[0]))
    assert np.allclose(results[0], results[1], atol=1e-4)


@pytest.mark.parametrize('backend', backends)
def test_fixed_step(backend, tmp_path):
    """the fixed-step rk4 integrator agrees with the adaptive one for a small
    enough step and unknown methods are rejected"""
    S = make_structure((make_layer('m', gilbert_damping=0.1), 1))
    delays = np.r_[0:20:0.5]*u.ps
    H_ext = np.r_[0, 0, 1.0]
    ref = simulation(LLG, S, backend, tmp_path)
    ref_map = ref.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=H_ext)
    rk4 = simulation(LLG, S, backend, tmp_path)
    rk4.backend_options = {'method': 'rk4', 'max_step': 10e-15}
    rk4_map = rk4.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=H_ext)
    assert np.allclose(convert_polar_to_cartesian(ref_map), convert_polar_to_cartesian(rk4_map),
                       atol=1e-5)
    with pytest.raises(ValueError):
        rk4.backend_options = {'method': 'euler'}
        rk4.get_magnetization_map(delays, init_mag=ALONG_X, H_ext=H_ext)


# sublattices: ferri- and antiferromagnets


def test_ferri_layer_and_initial_state(tmp_path):
    """sublattice bookkeeping: parameters, padding and the initial directions
    from the constituents of the mixed atom"""
    S = make_structure((make_ferri_layer('ferri'), 2), (make_layer('ferro'), 1))
    llg = simulation(LLG, S, 'scipy', tmp_path)
    assert llg.num_sublattices() == 2
    params = llg.get_magnetic_parameters(np.ones(3, dtype=bool))
    assert params.active.tolist() == [[1, 1], [1, 1], [1, 0]]
    assert np.allclose(params.mf_exch_couplings[0], J_FERRI)
    assert np.allclose(params.mf_exch_couplings[2, 1], 0)
    assert params.mag_saturations[2, 1] == 1  # neutral padding
    assert params.tables.shape[0:3] == (3, 2, 4)
    assert np.allclose(params.tables[2, 1, 0], 0)  # no equilibrium for padding
    init = llg.check_initial_magnetization([])
    m = convert_polar_to_cartesian(init)
    assert np.allclose(m[0, 0], [1, 0, 0])
    assert np.allclose(m[0, 1], [-1, 0, 0])
    assert np.allclose(m[2, 0], [1, 0, 0])
    assert np.allclose(m[2, 1], 0)
    # a single vector per layer follows the sign pattern of the ground state
    init = llg.check_initial_magnetization(np.array([1.0, 0.0, 0.0]))
    m = convert_polar_to_cartesian(init)
    assert np.allclose(m[0, 0], [0, 0, 1])
    assert np.allclose(m[0, 1], [0, 0, -1])
    with pytest.raises(ValueError):
        llg.check_initial_magnetization(np.zeros((3, 3, 3, 3)))


@pytest.mark.parametrize('backend', backends)
def test_ferrimagnet_precesses_at_larmor(backend, tmp_path):
    """the ferromagnetic mode of a ferrimagnet with equal gyromagnetic ratios
    precesses at the Larmor frequency of the applied field and the net
    magnetization is the weighted difference of the sublattices"""
    S = make_structure((make_ferri_layer('ferri', exchange_scale=0.05), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:5:0.05]*u.ps
    H = 1.0
    sub = llg.get_sublattice_magnetization_map(delays, H_ext=np.r_[0, 0, H])
    net = llg.get_magnetization_map(delays, H_ext=np.r_[0, 0, H])
    m = convert_polar_to_cartesian(sub)[:, 0]
    t = delays.to('s').magnitude
    omega = GAMMA*H
    assert np.allclose(m[:, 0, 0], np.cos(omega*t), atol=1e-3)
    assert np.allclose(m[:, 1, 0], -np.cos(omega*t), atol=1e-3)
    assert np.allclose(m[:, 1, 1], -np.sin(omega*t), atol=1e-3)
    net_xyz = convert_polar_to_cartesian(net)[:, 0]
    assert np.allclose(net_xyz[:, 0], (1e6 - 4e5)/(1.4e6)*np.cos(omega*t), atol=1e-3)


@pytest.mark.parametrize('backend', backends)
def test_ferrimagnet_cants_towards_field(backend, tmp_path):
    """in a field below the exchange fields the damped ferrimagnet cants: the
    sublattices stay nearly antiparallel while the sublattice with the larger
    atomic moment (RE) tilts towards the field and the other one away"""
    S = make_structure((make_ferri_layer('ferri', exchange_scale=0.05,
                                         gilbert_damping=[0.5, 0.5]), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:40:0.5]*u.ps
    sub = llg.get_sublattice_magnetization_map(delays, H_ext=np.r_[0, 0, 2.0])
    m = convert_polar_to_cartesian(sub)[:, 0]
    dots = np.sum(m[:, 0, :]*m[:, 1, :], axis=1)
    assert np.all(dots < -0.9)
    assert m[-1, 1, 2] > 0.3  # RE towards the field
    assert m[-1, 0, 2] < -0.1  # TM away from the field
    # the moment-weighted net magnetization points along the field
    assert 7.63*m[-1, 1, 2] + 2.217*m[-1, 0, 2] > 0


@pytest.mark.parametrize('backend', backends)
def test_antiferromagnet_has_no_net_moment(backend, tmp_path):
    """identical antiferromagnetically coupled sublattices stay antiparallel
    and compensate"""
    J = 0.01*np.array([[4e-20, -1e-20], [-1e-20, 4e-20]])
    S = make_structure((make_ferri_layer('afm', eff_spin=[1.5, 1.5],
                                         mag_moment=[2.2, 2.2]*u.bohr_magneton,
                                         mag_saturation=[1e6, 1e6]*u.J/u.T/u.m**3,
                                         gilbert_damping=[0.1, 0.1],
                                         mf_exch_coupling=J*u.J), 1))
    llg = simulation(LLG, S, backend, tmp_path)
    delays = np.r_[0:40:0.2]*u.ps
    H = 0.5
    net = llg.get_magnetization_map(delays, H_ext=np.r_[0, 0, H])
    sub = llg.get_sublattice_magnetization_map(delays, H_ext=np.r_[0, 0, H])
    m = convert_polar_to_cartesian(sub)[:, 0]
    # a perpendicular field cants the antiparallel sublattices symmetrically
    # by sin(theta) = H/(2 H_ex) towards the field, the in-plane components
    # remain compensated
    H_ex = 1e-22/(2.2*9.274e-24)
    net_xyz = convert_polar_to_cartesian(net)[:, 0]
    assert np.allclose(net_xyz[:, 0:2], 0, atol=1e-6)
    assert np.isclose(net_xyz[-1, 2], H/(2*H_ex), rtol=0.05)
    assert np.isclose(m[-1, 0, 2], m[-1, 1, 2], atol=1e-6)
    assert np.allclose(m[:, 0, 0:2], -m[:, 1, 0:2], atol=1e-6)


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
@pytest.mark.parametrize('cls', [LLG, iLLG, LLB])
def test_backends_agree_sublattices(cls, tmp_path):
    """both backends agree for a stack of a ferrimagnetic and a ferromagnetic
    layer, which exercises the sublattice padding"""
    scale = 1.0 if cls is LLB else 0.05
    ferri = make_ferri_layer('ferri', exchange_scale=scale, gilbert_damping=[0.02, 0.05],
                             inertial_time=[50, 50]*u.fs,
                             anisotropy=[[1e5, 0, 0], [0, 0, 5e4]]*u.J/u.m**3,
                             exch_stiffness=1e-12*u.J/u.m, lamda=[0.05, 0.1])
    ferro = make_layer('ferro', gilbert_damping=0.02, inertial_time=50*u.fs,
                       anisotropy=[2e5, 0, 0]*u.J/u.m**3, exch_stiffness=1e-12*u.J/u.m,
                       aniso_exponent=3)
    S = make_structure((ferri, 2), (ferro, 2))
    delays = np.r_[0:1:0.02]*u.ps if cls in (iLLG, LLB) else np.r_[0:5:0.1]*u.ps
    M = len(delays)
    L = S.get_number_of_layers()
    H_ext = np.r_[0.1, 0.0, 0.5]
    temp_map = 300 + 200*np.exp(-np.linspace(0, 4, M))[:, np.newaxis]*np.ones((1, L))

    results = []
    for backend in ('scipy', 'numba'):
        sim = simulation(cls, S, backend, tmp_path)
        kwargs = {'H_ext': H_ext}
        if cls is LLB:
            kwargs['temp_map'] = temp_map
        results.append(convert_polar_to_cartesian(
            sim.get_sublattice_magnetization_map(delays, **kwargs)))

    assert results[0].shape == (M, L, 2, 3)
    assert np.all(np.isfinite(results[0]))
    # the padded second sublattice of the ferromagnet stays zero
    assert np.allclose(results[0][:, 2:, 1, :], 0)
    assert np.allclose(results[0], results[1], atol=1e-4)


# LLB physics


@pytest.mark.parametrize('backend', backends)
@pytest.mark.parametrize('eff_spin', [0.5, np.inf])
def test_llb_relaxes_to_mean_field(backend, eff_spin, tmp_path):
    """the LLB norm relaxes to the mean-field magnetization of the
    temperature, the quantum one for a finite spin and the classical Langevin
    one for an infinite spin"""
    S = make_structure((make_layer('m', lamda=0.1, eff_spin=eff_spin), 1))
    llb = simulation(LLB, S, backend, tmp_path)
    delays = np.r_[0:20:0.2]*u.ps
    temp_map = 400*np.ones((len(delays), 1, 1))
    mag_map = llb.get_magnetization_map(delays, temp_map=temp_map, init_mag=ALONG_X,
                                        H_ext=np.r_[0, 0, 0.01])
    mf = llb.calc_mean_field_mag_map(temp_map[:, :, 0])
    reference = mean_field.mean_field_magnetization(400/630, eff_spin)
    assert np.isclose(mf[-1, 0], reference, atol=1e-3)
    assert np.isclose(mag_map[-1, 0, 0], mf[-1, 0], rtol=1e-2)


@pytest.mark.parametrize('backend', backends)
def test_llb_starts_in_equilibrium(backend, tmp_path):
    """without an explicit initial magnetization the layers start in the
    equilibrium of their initial temperature and stay there"""
    S = make_structure((make_layer('m', lamda=0.1), 3))
    llb = simulation(LLB, S, backend, tmp_path)
    delays = np.r_[0:10:0.5]*u.ps
    temp_map = 300*np.ones((len(delays), 3, 1))
    mag_map = llb.get_magnetization_map(delays, temp_map=temp_map)
    mf = llb.calc_mean_field_mag_map(temp_map[:, :, 0])
    assert np.allclose(mag_map[:, :, 0], mf, atol=1e-6)
    # the direction is the one of the atoms of the layers
    m = convert_polar_to_cartesian(mag_map)
    assert np.allclose(m[:, :, 0], mf, atol=1e-6)


@pytest.mark.parametrize('backend', backends)
def test_llb_ferrimagnet_relaxes_to_coupled_mean_field(backend, tmp_path):
    """both sublattice norms of a ferrimagnet relax to the coupled mean-field
    magnetizations and stay antiparallel"""
    S = make_structure((make_ferri_layer('ferri', lamda=[0.1, 0.1]), 1))
    llb = simulation(LLB, S, backend, tmp_path)
    # the physical exchange fields of >100 T relax the norms within a
    # fraction of a picosecond
    delays = np.r_[0:1:0.02]*u.ps
    T = 600.0
    temp_map = T*np.ones((len(delays), 1, 1))
    init_mag = np.array([[0.9, np.pi/2, 0.0], [0.9, np.pi/2, np.pi]])
    sub = llb.get_sublattice_magnetization_map(delays, temp_map=temp_map, init_mag=init_mag,
                                               H_ext=np.r_[0, 0, 0.01])
    mf = llb.calc_mean_field_mag_map(temp_map[:, :, 0])
    assert mf.shape == (len(delays), 1, 2)
    assert mf[0, 0, 0] > 0 and mf[0, 0, 1] < 0
    m = convert_polar_to_cartesian(sub)[-1, 0]
    assert np.isclose(sub[-1, 0, 0, 0], abs(mf[0, 0, 0]), rtol=2e-2)
    assert np.isclose(sub[-1, 0, 1, 0], abs(mf[0, 0, 1]), rtol=2e-2)
    assert np.dot(m[0], m[1]) < 0


@pytest.mark.parametrize('backend', backends)
def test_llb_survives_ordering_temperature(backend, tmp_path):
    """the LLB stays finite when a ferrimagnet is heated above and cooled
    below its ordering temperature, demagnetizes at the peak and recovers"""
    S = make_structure((make_ferri_layer('ferri', lamda=[0.1, 0.1]), 2),
                       (make_layer('ferro', lamda=0.1), 1))
    delays = np.r_[0:3:0.02]*u.ps
    L = S.get_number_of_layers()
    t = delays.to('s').magnitude
    tc = S.get_unique_layers()[1][0]._curie_temp
    temps = 300 + 1.5*tc*np.exp(-((t - 0.5e-12)/0.3e-12)**2)*(t > 0.3e-12) \
        + 0.5*tc*np.exp(-(t - 0.8e-12)/1e-12)*(t > 0.8e-12)
    temp_map = temps[:, np.newaxis]*np.ones((1, L))
    llb = simulation(LLB, S, backend, tmp_path)
    m = convert_polar_to_cartesian(llb.get_sublattice_magnetization_map(delays,
                                                                        temp_map=temp_map))
    assert np.all(np.isfinite(m))
    norms = np.sqrt(np.sum(m**2, axis=3))
    assert norms[np.argmax(temps), 0, 0] < 0.2
    assert norms[-1, 0, 0] > 0.3


# exchange relaxation and all-optical switching (Raposo et al. 2022)


def test_raposo_equilibrium(tmp_path):
    """the classical ordering temperature of the SN2 parameter set is 603 K,
    the equilibrium magnetizations at 300 K are 0.801 (TM) and 0.623 (RE) and
    a run at constant temperature starts in equilibrium and stays flat"""
    layer = make_raposo_layer(anisotropy=(0.0, 0.0))
    S = make_structure((layer, 1))
    llb = simulation(LLB, S, FAST_BACKEND, tmp_path)
    assert abs(layer.curie_temp.magnitude - 603) < 2
    assert np.allclose(layer.concentration, [0.75, 0.25])

    delays = np.r_[0:20:0.05]*u.ps
    temp_map = 300*np.ones((len(delays), 1, 1))
    sub = llb.get_sublattice_magnetization_map(delays, temp_map=temp_map)
    norms = sub[:, 0, :, 0]
    assert np.allclose(norms[0], [0.801, 0.623], atol=2e-3)
    assert np.max(np.abs(norms - norms[0])) < 1e-4
    m = convert_polar_to_cartesian(sub)[:, 0]
    assert np.all(m[:, 0, 2] > 0) and np.all(m[:, 1, 2] < 0)
    with pytest.raises(ValueError):
        S = make_structure((make_ferri_layer('three', eff_spin=[1, 1, 1],
                                             mf_exch_coupling=np.eye(3)*1e-21*u.J), 1))
        simulation(LLB, S, 'scipy', tmp_path).get_magnetization_map(delays[:2],
                                                                    temp_map=temp_map[:2])


@pytest.mark.parametrize('Q, switches', [(6e21, False), (12e21, True)])
def test_all_optical_switching_threshold(Q, switches, tmp_path):
    """Fig. 1 of Raposo et al.: below the threshold both sublattices recover
    along their original directions, above it the TM sublattice reverses via
    a transient ferromagnetic-like state and the RE follows"""
    S = make_structure((make_raposo_layer(), 1))
    delays = np.r_[0:12:0.005]*u.ps
    t = delays.to('s').magnitude
    temp_map = raposo_electron_temperature(Q, t)[:, np.newaxis, np.newaxis]
    llb = simulation(LLB, S, FAST_BACKEND, tmp_path)
    # the torque switches the integration to the fixed step automatically
    sub = llb.get_sublattice_magnetization_map(delays, temp_map=temp_map,
                                               exchange_relaxation=True)
    m = convert_polar_to_cartesian(sub)[:, 0]
    tm_z, re_z = m[:, 0, 2], m[:, 1, 2]
    assert np.all(np.isfinite(m))
    assert tm_z[0] > 0.79 and re_z[0] < -0.61
    if switches:
        assert tm_z[-1] < -0.5
        assert re_z[-1] > 0.0
        # transient ferromagnetic-like state: both along -z
        same = np.flatnonzero((tm_z < -0.01) & (re_z < -0.01))
        assert len(same) > 0
        assert 1.0e-12 < t[same[0]] < 2.5e-12
        assert 2.5e-12 < t[same[-1]] < 4.5e-12
    else:
        assert tm_z[-1] > 0.6
        assert re_z[-1] < -0.3
        assert np.all(tm_z > -0.05)


def test_llb_without_torque_does_not_switch(tmp_path):
    """the control of the reference (their Fig. S4): without the
    exchange-relaxation torque the LLB cannot reverse the TM sublattice at
    the switching fluence"""
    S = make_structure((make_raposo_layer(exch_relax_rate=0.0), 1))
    delays = np.r_[0:12:0.005]*u.ps
    temp_map = raposo_electron_temperature(12e21, delays.to('s').magnitude)[:, None, None]
    llb = simulation(LLB, S, FAST_BACKEND, tmp_path)
    llb.backend_options = {'method': 'rk4', 'max_step': 1e-15}
    with warnings.catch_warnings():
        # the quenched sublattice may stick at the fixed point m = 0
        warnings.simplefilter('ignore')
        sub = llb.get_sublattice_magnetization_map(delays, temp_map=temp_map,
                                                   exchange_relaxation=True)
    m = convert_polar_to_cartesian(sub)[:, 0]
    assert np.all(np.isfinite(m))
    assert m[-1, 0, 2] > -0.05


@pytest.mark.skipif(not HAS_NUMBA, reason='numba is not installed')
def test_exchange_relaxation_backends_agree(tmp_path):
    """both backends agree with the same fixed step through the reversal"""
    S = make_structure((make_raposo_layer(), 1))
    delays = np.r_[0:5:0.005]*u.ps
    temp_map = raposo_electron_temperature(12e21, delays.to('s').magnitude)[:, None, None]
    results = []
    for backend in ('scipy', 'numba'):
        llb = simulation(LLB, S, backend, tmp_path)
        results.append(convert_polar_to_cartesian(
            llb.get_sublattice_magnetization_map(delays, temp_map=temp_map,
                                                 exchange_relaxation=True)))
    assert np.all(np.isfinite(results[0]))
    assert np.allclose(results[0], results[1], atol=1e-4)
    # the TM sublattice has reversed within the first 5 ps
    assert results[0][-1, 0, 0, 2] < 0


def test_exchange_relaxation_torque_direction(tmp_path):
    """the torque of a quenched TM sublattice points along the RE sublattice
    that is above its equilibrium (the transient ferromagnetic-like state)
    and vanishes without two sublattices or a rate"""
    S = make_structure((make_raposo_layer(), 1))
    llb = simulation(LLB, S, 'scipy', tmp_path)
    params = llb.get_magnetic_parameters(np.ones(1, dtype=bool), temp_max=2000.0,
                                         exchange_relaxation=True)
    eq = mean_field.interpolate_tables(params.temp_grid, params.tables, np.r_[2000.0])
    m = np.array([[[0.0, 0.0, 0.01], [0.0, 0.0, -0.5]]])
    m_norm = np.sqrt(np.sum(m**2, axis=2))
    B_par = magnetization_scipy.longitudinal_field(m, m_norm, eq[..., 0], eq[..., 3], params)
    torque = magnetization_scipy.exchange_relaxation_torque(m_norm, B_par, eq[..., 1], params)
    assert torque[0, 0, 2] < 0  # TM pulled along the RE (-z)
    assert torque[0, 1, 2] > 0  # RE loses moment
    assert 1e9 < abs(torque[0, 0, 2]) < 1e17
    off = params._replace(exch_relax_rates=np.zeros(1))
    assert np.allclose(magnetization_scipy.exchange_relaxation_torque(m_norm, B_par, eq[..., 1],
                                                                      off), 0)
    single = llb.get_magnetic_parameters(np.ones(1, dtype=bool), exchange_relaxation=True)
    single = single._replace(active=np.array([[1.0, 0.0]]))
    assert np.allclose(magnetization_scipy.exchange_relaxation_torque(m_norm, B_par, eq[..., 1],
                                                                      single), 0)
