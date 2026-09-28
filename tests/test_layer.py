#!/usr/bin/env python

import numpy as np
import pytest
from pint.testing import assert_allclose as assert_approx
from pint.testing import assert_equal

from udkm1Dsim import u

# tests

# Layer

def test_layer_id(layer):
    assert layer.id == 'layer'


def test_layer_name(layer):
    assert layer.name == 'base layer'


def test_layer_roughness(layer):
    assert_equal(layer.roughness, 0.5*u.angstrom)


def test_layer_deb_wal_fac(layer):
    assert_equal(layer.deb_wal_fac[0](300), 1e-20)


def test_layer_sound_vel(layer):
    assert_equal(layer.sound_vel, 6*u.nm/u.ps)


def test_layer_phonon_damping(layer):
    assert_equal(layer.phonon_damping, 1*u.kg/u.s)


def test_layer_opt_pen_depth(layer):
    # asserat_equal does not work on because of last digit uncertainty
    assert_approx(layer.opt_pen_depth, 10*u.nm)


def test_layer_opt_ref_index(layer):
    assert layer.opt_ref_index == 5-3j


def test_layer_opt_ref_index_per_strain(layer):
    assert layer.opt_ref_index_per_strain == 1-1j


def test_layer_therm_cond(layer):
    assert layer.therm_cond[0](300) == 1


def test_layer_therm_cond_str(layer):
    assert layer.therm_cond_str[0] == '1.0'


def test_layer_lin_therm_exp(layer):
    assert layer.lin_therm_exp[0](300) == 1e-5


def test_layer_lin_therm_exp_str(layer):
    assert layer.lin_therm_exp_str[0] == '1e-05'


def test_layer_int_lin_therm_exp(layer):
    assert layer.int_lin_therm_exp[0](300) == 3e-3


def test_layer_int_lin_therm_exp_str(layer):
    assert layer.int_lin_therm_exp_str[0] == '1.0e-5*T'


def test_layer_nonintegratable_lin_therm_exp(layer):
    with pytest.warns(UserWarning):
        layer.lin_therm_exp = '1/abs(T-300)'
    # reset to original value
    layer.lin_therm_exp = 1e-5


def test_layer_heat_capacity(layer):
    assert layer.heat_capacity[0](300) == 10


def test_layer_bad_property_string_raises(layer):
    """a property that cannot be parsed must name itself and its layer instead
    of being silently swallowed"""
    with pytest.raises(ValueError, match='cannot be converted into a sympy expression'):
        layer.heat_capacity = '455.2 +* 0.112*T'
    # restore the fixture for the remaining tests
    layer.heat_capacity = 10*(u.J/u.kg/u.K)


def test_layer_heat_capacity_str(layer):
    assert layer.heat_capacity_str[0] == '10.0'


def test_layer_int_heat_capacity(layer):
    assert layer.int_heat_capacity[0](300) == 3000.0


def test_layer_int_heat_capacity_str(layer):
    assert layer.int_heat_capacity_str[0] == '10.0*T'


def test_layer_nonintegratable_heat_capacity(layer):
    with pytest.warns(UserWarning):
        layer.heat_capacity = '1/abs(T-300)'
    # reset to original value
    layer.heat_capacity = 10*(u.J/u.kg/u.K)


def test_layer_sub_system_coupling(layer):
    assert layer.sub_system_coupling[0](0) == 0


def test_layer_num_subsystems(layer):
    assert layer.num_sub_systems == 1


def test_layer_eff_spin(layer):
    assert layer.eff_spin == 1


def test_layer_curie_temp(layer):
    assert_equal(layer.curie_temp, 100*u.K)


def test_layer_mf_exch_coupling(layer):
    assert_approx(layer.mf_exch_coupling, 2.07e-21*u.m**2*u.kg/u.s**2, rtol=1e-2)


def test_layer_lamda(layer):
    assert layer.lamda == 1


def test_layer_mag_moment(layer):
    # asserat_equal does not work on because of last digit uncertainty
    assert_approx(layer.mag_moment, 1*u.bohr_magneton, rtol=1e-2)


def test_layer_aniso_exponent(layer):
    assert layer.aniso_exponent == 1


def test_layer_anisotropy(layer):
    assert_equal(layer.anisotropy, [1, 2, 3]*u.J/u.m**3)


def test_layer_exch_stiffness(layer):
    assert_equal(layer.exch_stiffness, 1*u.J/u.m)


def test_layer_mag_saturation(layer):
    assert_equal(layer.mag_saturation, 1*u.J/u.T/u.m**3)


def test_layer_gilbert_damping(layer):
    assert layer.gilbert_damping == 0.01


def test_layer_inertial_time(layer):
    assert_approx(layer.inertial_time, 100*u.fs)


def test_layer_magnetoelastic_coupling(layer):
    assert_equal(layer.magnetoelastic_coupling, 1e6*u.J/u.m**3)


def test_layer_exch_relax_rate(layer):
    """the exchange-relaxation rate is off by default and a plain float"""
    assert layer.exch_relax_rate == 0.0
    layer.exch_relax_rate = 0.013
    assert layer.exch_relax_rate == 0.013
    layer.exch_relax_rate = 0.0


def test_layer_concentration(properties):
    """the sublattice concentrations default to equal shares, to the fractions
    of a mixed atom with one constituent per sublattice, and can be set"""
    import udkm1Dsim as ud
    from udkm1Dsim import Layer
    single = Layer(id='ferro', name='ferro', **properties)
    assert single.concentration == 1.0
    props = dict(properties)
    J = np.array([[4e-20, -3e-21], [-1e-20, 4e-21]])
    props.update({'eff_spin': [1.5, 3.5], 'mag_moment': [2.2, 7.6]*u.bohr_magneton,
                  'mf_exch_coupling': J*u.J})
    layer = Layer(id='ferri', name='ferri', **props)
    assert np.allclose(layer.concentration, [0.5, 0.5])
    layer.concentration = [0.75, 0.25]
    assert np.allclose(layer.concentration, [0.75, 0.25])
    assert layer.check_sublattices() == 2
    with pytest.raises(ValueError):
        layer.concentration = [1, 2, 3]
        layer.check_sublattices()
    tm = ud.Atom('Fe')
    re = ud.Atom('Gd')
    mixed = ud.AtomMixed('GdFe')
    mixed.add_atom(tm, 0.8)
    mixed.add_atom(re, 0.2)
    amorph = ud.AmorphousLayer('ferri', 'ferri', thickness=1*u.nm, density=8000*u.kg/u.m**3,
                               atom=mixed, **props)
    assert np.allclose(amorph.concentration, [0.8, 0.2])
    assert '_concentration' in amorph.get_property_dict(types='magnetic')
    amorph.__str__()


def test_layer_magnetic_property_dict(layer):
    """the magnetic hash must cover all parameters the magnetization kernels use"""
    props = layer.get_property_dict(types='magnetic')
    for key in ['_curie_temp', '_eff_spin', '_aniso_exponent', '_anisotropy', '_exch_stiffness',
                '_mag_saturation', '_mag_moment', '_lamda', '_gilbert_damping',
                '_inertial_time', '_magnetoelastic_coupling', '_mf_exch_coupling',
                '_exch_relax_rate']:
        assert key in props


def test_layer_sublattices(properties):
    """per-sublattice lists, the exchange matrix and the derived ordering
    temperature of a two-sublattice (ferrimagnetic) layer"""
    import scipy.constants as constants

    from udkm1Dsim import Layer
    props = dict(properties)
    props.update({'eff_spin': [1.5, 3.5], 'mag_moment': [2.2, 7.6]*u.bohr_magneton,
                  'lamda': [0.05, 0.1], 'mag_saturation': [1e6, 5e5]*u.J/u.T/u.m**3,
                  'anisotropy': [[1e5, 0, 0], [2e5, 0, 0]]*u.J/u.m**3})
    # without an exchange matrix a multi-sublattice layer must warn
    with pytest.warns(UserWarning):
        layer = Layer(id='ferri', name='ferri', **props)
    assert layer.num_sublattices == 2
    assert np.allclose(layer.eff_spin, [1.5, 3.5])
    assert layer.anisotropy.magnitude.shape == (2, 3)
    # without an exchange matrix there is no mean-field coupling
    assert np.allclose(layer.mf_exch_coupling.magnitude, 0)
    J = np.array([[4e-20, -3e-21], [-1e-20, 4e-21]])
    layer.mf_exch_coupling = J*u.J
    assert np.allclose(layer.mf_exch_coupling.magnitude, J)
    # the ordering temperature is the largest eigenvalue of (S+1)/(3S) J / k_B
    factors = (np.r_[1.5, 3.5]+1)/(3*np.r_[1.5, 3.5])
    tc = np.max(np.linalg.eigvals(factors[:, None]*J)).real/constants.k
    assert np.isclose(layer.curie_temp.magnitude, tc)
    assert np.allclose(layer.sublattice_sign_pattern(), [1, -1])
    assert layer.check_sublattices() == 2
    # a single-sublattice layer derives the exchange from the Curie temperature
    single = Layer(id='ferro', name='ferro', **properties)
    assert np.isclose(single.mf_exch_coupling.magnitude, 3*1/2*constants.k*100)
    # and back: setting the exchange derives the Curie temperature
    single.mf_exch_coupling = 3*1/2*constants.k*200*u.J
    assert np.isclose(single.curie_temp.magnitude, 200)
    with pytest.warns(UserWarning):
        single.curie_temp = 300*u.K
    assert np.isclose(single.curie_temp.magnitude, 200)
    # the matrix can be given on construction
    ferri = Layer(id='ferri2', name='ferri2', mf_exch_coupling=J*u.J, **props)
    assert np.isclose(ferri.curie_temp.magnitude, tc)
    with pytest.raises(ValueError):
        layer.eff_spin = [1, 2, 3]
        layer.check_sublattices()


@pytest.mark.parametrize('input, expected, expected_str',
                         [(1, 1.0, '1.0'),
                          (1.0, 1.0, '1.0'),
                          (1.0*u.m, 1.0, '1.0'),
                          (1.0*u.nm, 1.0e-9, '1e-09'),
                          ('1', 1.0, '1'),
                          ('1.0', 1.0, '1.0'),
                          ('1.0*T', 300.0, '1.0*T'),
                          ('1.0*T_0', 300.0, '1.0*T_0'),
                          ('lambda T: 1.0*T', 300.0, '1.0*T'),
                          ])
def test_layer_check_input(layer, input, expected, expected_str):
    output, output_str = layer.check_input(input)
    if isinstance(input, str) and '_' in input:
        assert output[0]([300]) == expected
    else:
        assert output[0](300) == expected
    assert output_str[0] == expected_str


@pytest.mark.parametrize('input, expected, expected_str',
                         [([1, 2, 3], [1, 2, 3], ['1.0', '2.0', '3.0']),
                          ([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], ['1.0', '2.0', '3.0']),
                          ([1.0*u.m, 2.0*u.m, 3.0*u.m], [1.0, 2.0, 3.0], ['1.0', '2.0', '3.0']),
                          ([1.0*u.nm, 2.0*u.nm, 2.0*u.nm], [1.0e-9, 2.0e-9, 2.0e-9],
                           ['1e-09', '2e-09', '2e-09']),
                          (['1', '2', '3'], [1.0, 2.0, 3.0], ['1', '2', '3']),
                          (['1.0', '2.0', '3.0'], [1.0, 2.0, 3.0],
                           ['1.0', '2.0', '3.0']),
                          (['1.0*T', '2.0*T', '3.0*T'], [300.0, 600.0, 900.0],
                           ['1.0*T', '2.0*T', '3.0*T']),
                          (['1.0*T_0', '2.0*T_1', '3.0*T_2'], [300.0, 600.0, 900.0],
                           ['1.0*T_0', '2.0*T_1', '3.0*T_2']),
                          (['lambda T: 1.0*T', 'lambda T: 2.0*T', 'lambda T: 3.0*T'],
                           [300.0, 600.0, 900.0], ['1.0*T', '2.0*T', '3.0*T']),
                          ])
def test_layer_check_input_list(layer, input, expected, expected_str):
    output, output_str = layer.check_input(input)
    for i, _input in enumerate(input):
        if isinstance(_input, str) and '_' in _input:
            assert output[i]([300, 300, 300]) == expected[i]
        else:
            assert output[i](300) == pytest.approx(expected[i], rel=1e-2)
        assert output_str[i] == expected_str[i]


def test_layer_get_property_dict(layer):
    assert layer.get_property_dict(types='all') == vars(layer)
    layer.get_property_dict(types='heat')
    layer.get_property_dict(types='phonon')
    layer.get_property_dict(types='xray')
    layer.get_property_dict(types='optical')
    layer.get_property_dict(types='magnetic')


def test_layer_set_ho_spring_constants(layer):
    assert layer.spring_const == 0.
    layer.set_ho_spring_constants([1.0, 2.0, 3.0])
    assert np.allclose(layer.spring_const, [0., 1.0, 2.0, 3.0])


def test_layer_set_opt_pen_depth_from_ref_index(layer):
    layer.set_opt_pen_depth_from_ref_index(800*u.nm)
    assert_approx(layer.opt_pen_depth, 21.22*u.nm, rtol=1e-2)


# Vacuum, AmorphousLayer & UnitCell (need atoms, mass, area to be set)


@pytest.mark.parametrize('fixture_name',
                         ['vacuum', 'amorphous_layer', 'unit_cell'])
def test_layer_to_str(request, fixture_name):
    layer = request.getfixturevalue(fixture_name)
    layer.__str__()


@pytest.mark.parametrize('fixture_name, expected',
                         [('vacuum', 1.0*u.nm),
                          ('amorphous_layer', 1.0*u.nm),
                          ('unit_cell', 5.0*u.angstrom),])
def test_layer_thickness(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    assert_approx(layer.thickness, expected, rtol=1e-2)


@pytest.mark.parametrize('fixture_name, expected',
                         [('vacuum', 0.0*u.kg),
                          ('amorphous_layer', 5e-26*u.kg),
                          ('unit_cell', 2.51e-25*u.kg),])
def test_layer_mass(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    assert_approx(layer.mass, expected, rtol=1e-2)


@pytest.mark.parametrize('fixture_name, expected',
                         [('vacuum', 1e-20*u.m**2),
                          ('amorphous_layer', 1e-20*u.m**2),
                          ('unit_cell', 2.5e-19*u.m**2),])
def test_layer_area(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    assert_approx(layer.area, expected, rtol=1e-2)


@pytest.mark.parametrize('fixture_name, expected',
                         [('vacuum', 1e-29*u.m**3),
                          ('amorphous_layer', 1e-29*u.m**3),
                          ('unit_cell', 1.25e-28*u.m**3),])
def test_layer_volume(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    assert_approx(layer.volume, expected, rtol=1e-2)


@pytest.mark.parametrize('fixture_name, expected',
                         [('amorphous_layer', 30000000.0*u.kg**0.5/u.m**2),
                          ('unit_cell', 2414871.22*u.kg**0.5/u.m**2),])
def test_layer_get_acoustic_impedance(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    assert_approx(layer.get_acoustic_impedance(), expected, rtol=1e-2)


@pytest.mark.parametrize('fixture_name, expected',
                         [('amorphous_layer', 1.8),
                          ('unit_cell', 1.45),])
def test_layer_calc_spring_const(request, fixture_name, expected):
    layer = request.getfixturevalue(fixture_name)
    layer.calc_spring_const()
    assert_approx(layer.spring_const[0], expected, rtol=1e-2)


# AmorphousLayer


def test_amorphous_layer_atom(amorphous_layer, atom_iron):
    assert amorphous_layer.atom == atom_iron


def test_amorphous_layer_magnetization(amorphous_layer):
    assert amorphous_layer.magnetization['amplitude'] == 0.5
    assert_equal(amorphous_layer.magnetization['phi'], 0*u.deg)
    assert_equal(amorphous_layer.magnetization['gamma'], 180*u.deg)


# UnitCell


def test_unit_cell_crystal_axis(unit_cell):
    assert_approx(unit_cell.a_axis, 5.0*u.angstrom, rtol=1e-2)
    assert_approx(unit_cell.b_axis, 5.0*u.angstrom, rtol=1e-2)
    assert_approx(unit_cell.c_axis, 5.0*u.angstrom, rtol=1e-2)


def test_unit_cell_number_atoms(unit_cell):
    assert unit_cell.num_atoms == 3


# test_visualize() fails on certain virtual machine due to TCL error


def test_unit_cell_add_multiple_atoms(unit_cell, atom_oxygen):
    unit_cell.add_multiple_atoms(atom_oxygen, 0.5, 2)


def test_unit_cell_get_atom_ids(unit_cell):
    assert unit_cell.get_atom_ids() == ['Sr', 'O', 'Ti']


def test_unit_cell_get_atom_positions(unit_cell):
    assert np.allclose(unit_cell.get_atom_positions(), [0, 0.5, 0.5, 0.5, 1])
    assert np.allclose(unit_cell.get_atom_positions(0.1), [0, 0.55, 0.55, 0.55, 1.1])
