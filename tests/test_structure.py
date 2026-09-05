#!/usr/bin/env python

import copy

import numpy as np
import pint
import pytest
import sympy
from pint.testing import assert_allclose
from unittest.mock import patch

from udkm1Dsim import Layer, Structure

u = pint.get_application_registry()
u.formatter.default_format = '.4g~P'


# tests


def test_structure_str(structure):
    structure.__str__()


def test_thickness(structure):
    assert_allclose(structure.thickness, 150*u.nm, rtol=1e-2)


# test_visualize() fails on certain virtual machine due to TCL error


def test_structure_get_hash(structure):
    structure.get_hash()


@pytest.mark.parametrize('fixture_name', ['layer',
                                          'vacuum',
                                          'amorphous_layer',
                                          'unit_cell',
                                          'structure'
                                          ])
def test_structure_add_sub_structure(request, fixture_name, structure):
    substructure = request.getfixturevalue(fixture_name)
    struc_copy = copy.deepcopy(structure)
    if isinstance(substructure, Structure):
        with pytest.warns(UserWarning):
            struc_copy.add_sub_structure(substructure, 10)
    else:
        struc_copy.add_sub_structure(substructure, 10)


@pytest.mark.parametrize('fixture_name', ['layer',
                                          'vacuum',
                                          'amorphous_layer',
                                          'unit_cell',
                                          'structure'
                                          ])
def test_structure_add_superstrate(request, fixture_name, structure):
    substructure = request.getfixturevalue(fixture_name)
    struc_copy = copy.deepcopy(structure)
    if isinstance(substructure, Structure):
        with pytest.raises(TypeError):
            struc_copy.add_superstrate(substructure)
    else:
        struc_copy.add_superstrate(substructure)


@pytest.mark.parametrize('fixture_name', ['layer',
                                          'vacuum',
                                          'amorphous_layer',
                                          'unit_cell',
                                          'structure'
                                          ])
def test_structure_add_substrate(request, fixture_name, structure):
    substructure = request.getfixturevalue(fixture_name)
    struc_copy = copy.deepcopy(structure)
    if isinstance(substructure, Structure):
        with pytest.raises(TypeError):
            struc_copy.add_substrate(substructure)
    else:
        struc_copy.add_substrate(substructure)


def test_get_number_of_sub_structures(structure):
    assert structure.get_number_of_sub_structures() == 5


def test_get_number_of_layers(structure):
    assert structure.get_number_of_layers() == 280


def test_get_number_of_unique_layers(structure):
    assert structure.get_number_of_unique_layers() == 4


def test_get_unique_layers(structure):
    layer_ids, _ = structure.get_unique_layers()
    assert layer_ids == ['amorphous_layer_Fe', 'amorphous_layer_O', 'unit_cell_Fe', 'unit_cell_O']


def test_get_layer_vectors(structure):
    structure.get_layer_vectors()


def test_get_all_positions_per_unique_layer(structure):
    pos = structure.get_all_positions_per_unique_layer()
    assert np.allclose(pos['amorphous_layer_Fe'], [0, 1, 2, 3, 4, 5, 6, 7, 8, 9])


def test_get_distances_of_layers(structure):
    d_start, _, _ = structure.get_distances_of_layers()
    assert_allclose(np.sum(d_start), 2.22e-05*u.m, rtol=1e-2)


def test_get_distances_of_interfaces(structure):
    assert_allclose(np.sum(structure.get_distances_of_interfaces()), 3.68e-6*u.m, rtol=1e-2)


def test_interp_distance_at_interfaces(structure):
    structure.interp_distance_at_interfaces(N=11)


def test_get_layer_property_vector(structure):
    structure.get_layer_property_vector('density')
    structure.get_layer_property_vector('_density')
    structure.get_layer_property_vector('heat_capacity')
    structure.get_layer_property_vector('spring_const')


def test_get_layer_property_vector_per_unique_layer(structure):
    """the property must be determined once per unique layer and not once per
    position of that layer within the structure"""
    counter = {'count': 0}
    heat_capacity = Layer.heat_capacity

    def counting_heat_capacity(self):
        counter['count'] += 1
        return heat_capacity.fget(self)

    with patch.object(Layer, 'heat_capacity', property(counting_heat_capacity)):
        prop = structure.get_layer_property_vector('heat_capacity')

    assert len(prop) == structure.get_number_of_layers()
    # a few additional accesses are required to determine the type of the
    # property, but the number must not scale with the number of layers
    assert counter['count'] <= structure.get_number_of_unique_layers() + 3
    assert counter['count'] < structure.get_number_of_layers()

    # each position must hold the very same property as the unique layer it
    # refers to
    handles = structure.get_layer_vectors()[2]
    for i, handle in enumerate(handles):
        assert prop[i] is handle.heat_capacity


def test_get_layer_property_vector_backend_error(structure, amorphous_layer_oxygen):
    """a property that cannot be compiled must name the layer, the property and
    the backend, and it must fail while the properties are assembled, i.e.
    before any time integration has started"""
    layer = amorphous_layer_oxygen
    expressions = layer._heat_capacity_exp
    # an expression whose string representation cannot be parsed back
    layer._heat_capacity_exp = [sympy.Symbol('a b c')]
    layer.clear_lambdified_property('heat_capacity')
    try:
        with pytest.raises(ValueError, match='cannot be compiled'):
            structure.get_layer_property_vector('heat_capacity', backend='scipy')
    finally:
        layer._heat_capacity_exp = expressions
        layer.clear_lambdified_property('heat_capacity')


def test_get_layer_property_vector_backend(structure):
    """with a backend the temperature-dependent properties are compiled but
    must still evaluate to the same values"""
    for name in ('therm_cond', 'heat_capacity', 'sub_system_coupling'):
        stored = structure.get_layer_property_vector(name)
        compiled = structure.get_layer_property_vector(name, backend='scipy')
        assert len(compiled) == len(stored)
        for entry_compiled, entry_stored in zip(compiled, stored):
            for func_compiled, func_stored in zip(entry_compiled, entry_stored):
                assert func_compiled(300.) == func_stored(300.)


def test_get_layer_handle(structure):
    structure.get_layer_handle(0)


def test_reverse(structure):
    structure.reverse()
