#!/usr/bin/env python

# The MIT License (MIT)
# Copyright (c) 2020 Daniel Schick
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
# EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
# MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
# IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
# DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
# OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE
# OR OTHER DEALINGS IN THE SOFTWARE.

__all__ = ['Layer', 'Vacuum', 'AmorphousLayer', 'UnitCell']

__docformat__ = 'restructuredtext'

import warnings
from inspect import isfunction

import numpy as np
import pint
import scipy.constants as constants
from scipy.integrate import quad
from sympy import integrate, lambdify, symarray, symbols, sympify
from sympy.printing.str import sstr
from tabulate import tabulate

from .atoms import Atom, AtomMixed

u = pint.get_application_registry()
Q_ = u.Quantity


def expression_to_str(expression):
    """expression_to_str

    Returns the string representation of a sympy expression of a material
    property. The precision of floats is not printed in full in order to
    return e.g. ``10.0`` instead of ``10.0000000000000``.

    Args:
        expression (sympy.Expr): sympy expression of a material property.

    Returns:
        expression_str (str): string representation of the expression.

    """
    return sstr(expression, full_prec=False)


def lambdify_expression(expression, k):
    """lambdify_expression

    Returns the function handle of a sympy expression of a material property.

    Properties that depend on the temperatures of several sub-systems, which
    are given by the symbols ``T_0``, ``T_1``, ..., are lambdified with a
    ``symarray`` as argument, all others with the scalar symbol ``T``.

    Args:
        expression (sympy.Expr): sympy expression of a material property.
        k (int): number of sub-systems.

    Returns:
        function (@lambda): function handle of the expression.

    """
    if any(str(symbol).startswith('T_') for symbol in expression.free_symbols):
        return lambdify([symarray('T', k)], expression, modules='numpy')

    return lambdify(symbols('T'), expression, modules='numpy')


def sublattice_array(value, name):
    """sublattice_array

    Converts a per-sublattice magnetic property, given as a scalar or a list
    of one value per sublattice, into a one-dimensional float array in SI
    base units. Pint quantities, lists of quantities and plain numbers are
    accepted.

    Args:
        value (float, Quantity, list): scalar or per-sublattice values.
        name (str): name of the property for error messages.

    Returns:
        values (ndarray[float]): per-sublattice values in SI base units.

    """
    if isinstance(value, Q_):
        values = np.atleast_1d(np.asarray(value.to_base_units().magnitude, dtype=float))
    elif isinstance(value, (list, tuple)):
        values = np.array([v.to_base_units().magnitude if isinstance(v, Q_) else v
                           for v in value], dtype=float)
    else:
        values = np.atleast_1d(np.asarray(value, dtype=float))
    if values.ndim != 1 or values.size == 0:
        raise ValueError(f'The magnetic property _{name:s}_ must be a scalar or a list with one '
                         'value per sublattice!')
    return values


def scalar_or_array(values):
    """scalar_or_array

    Returns a single-element array as a float and any other array unchanged,
    so that single-sublattice layers keep their scalar interface.

    Args:
        values (ndarray[float]): per-sublattice values.

    Returns:
        value (float, ndarray[float]): scalar or array.

    """
    values = np.asarray(values)
    if values.size == 1:
        return float(values.reshape(-1)[0])
    return values


def _format_quantity(quantity):
    """_format_quantity

    Formats a scalar or array quantity for the string representation of a
    layer, falling back to the plain string of array quantities that pint
    cannot format with a precision.

    Args:
        quantity (Quantity): scalar or array quantity.

    Returns:
        text (str): formatted quantity.

    """
    try:
        return f'{quantity:.4g~P}'
    except (TypeError, ValueError):
        return f'{quantity:~P}'


class Layer:
    r"""Layer

    Base class of real physical layers, such as amorphous layers and unit cells.

    It holds different structural, thermal, and elastic properties that are
    relevant for simulations.

    Args:
        id (str): id of the layer.
        name (str): name of the layer.

    Keyword Args:
        roughness (float): gaussian width of the top roughness of a layer.
        deb_wal_fac (float): Debye Waller factor.
        sound_vel (float): sound velocity.
        phonon_damping (float): phonon damping.
        opt_pen_depth (float): optical penetration depth.
        opt_ref_index (float): refractive index.
        opt_ref_index_per_strain (float): change of refractive index per strain.
        voigt_constant (complex): magneto-optical Voigt constant :math:`Q`.
        heat_capacity (float): heat capacity.
        therm_cond (float): thermal conductivity.
        lin_therm_exp (float): linear thermal expansion.
        sub_system_coupling (float): sub-system coupling.

    Attributes:
        id (str): id of the layer.
        name (str): name of the layer.
        thickness (float): thickness of the layer [m].
        mass (float): mass of the layer [kg].
        mass_unit_area (float): mass of layer normalized to unit area of 1 Å² [kg].
        density (float): density of the layer [kg/m³].
        area (float): area of layer [m²].
        volume (float): volume of layer [m³].
        roughness (float): gaussian width of the top roughness of a layer [m].
        deb_wal_fac (list[@lambda]): list of T-dependent Debye-Waller factors
            `\langle u^2\rangle` [m²].
        sound_vel (float): longitudinal sound velocity in the layer [m/s].
        spring_const (ndarray[float]): spring constant of the layer [kg/s²]
            and higher orders.
        phonon_damping (float): damping constant of phonon propagation [kg/s].
        phonon_viscosity (float): longitudinal viscosity :math:`\eta` of the
            strain rate :math:`\sigma = \eta\,\dot{\epsilon}` [Pa s].
        opt_pen_depth (float): optical penetration depth of the layer [m].
        opt_ref_index (ndarray[float]): optical refractive index - real
           and imagenary part :math:`n + i\kappa`.
        opt_ref_index_per_strain (ndarray[float]): optical refractive
           index change per strain - real and imagenary part
           :math:`\frac{d n}{d \eta} + i\frac{d \kappa}{d \eta}`.
        voigt_constant (complex): magneto-optical Voigt constant :math:`Q`
           of the off-diagonal dielectric tensor element
           :math:`\varepsilon_{xy} = i\,\varepsilon_{xx}\,Q\,m_z`.
        therm_cond (list[@lambda]): list of T-dependent thermal conductivity
            [W/(m K)].
        lin_therm_exp (list[@lambda]): list of T-dependent linear thermal
           expansion coefficient (relative).
        int_lin_therm_exp (list[@lambda]): list of T-dependent integrated
           linear thermal expansion coefficient.
        heat_capacity (list[@lambda]): list of T-dependent heat capacity
           function [J/(kg K)].
        int_heat_capacity (list[@lambda]): list of T-dependent integrated heat
           capacity function.
        sub_system_coupling (list[@lambda]): list of coupling functions of
           different subsystems [W/m³].
        num_sub_systems (int): number of subsystems for heat and phonons
           (electrons, lattice, spins, ...).
        eff_spin (float): effective spin.
        curie_temp (float): Curie temperature [K].
        mf_exch_coupling (float): mean field exchange coupling constant [m²kg/s²].
        lamda (float): intrinsic coupling to bath parameter.
        mag_moment (float): atomic magnetic moment [mu_Bohr].
        aniso_exponent(ndarray[float]): exponent of T-dependence uniaxial
            anisotropy.
        anisotropy (ndarray[float]): anisotropy at T=0 K [J/m³] as x,y,z component vector.
        exch_stiffness (float): exchange stiffness at T=0 K [J/m].
        mag_saturation (float): saturation magnetization at 0 K [J/T/m³].
        gilbert_damping (float): Gilbert damping parameter of the LLG.
        inertial_time (float): inertial relaxation time of the inertial LLG [s].
        magnetoelastic_coupling (float, ndarray[float]): magnetoelastic
            coupling constants at T=0 K [J/m³] of the energy density
            :math:`\epsilon_{zz}\sum_k b_k m_k^2`. A scalar (or one scalar
            per sublattice) is :math:`b_z = B_1`, a vector
            :math:`(b_x, b_y, b_z)` per sublattice is given as
            :math:`P \times 3` array.
        exch_relax_rate (float): dimensionless inter-sublattice
            exchange-relaxation rate :math:`\lambda_\mathrm{ex}`.
        concentration (ndarray[float]): concentrations of the sublattices.

    """

    # material properties that are not stored as attributes but are derived
    # from the stored sympy expressions on the fly
    derived_properties = ('therm_cond_str', 'heat_capacity_str',
                          'sub_system_coupling_str')

    def __init__(self, id, name, **kwargs):
        self.id = id
        self.name = name
        self.num_sub_systems = 1
        self.roughness = kwargs.get('roughness', 0.0*u.nm)
        self.spring_const = np.array([0.0])
        self.deb_wal_fac = kwargs.get('deb_wal_fac', 0.0)
        self.sound_vel = kwargs.get('sound_vel', 0.0*u.m/u.s)
        self.phonon_damping = kwargs.get('phonon_damping', 0.0*u.kg/u.s)
        self.phonon_viscosity = kwargs.get('phonon_viscosity', 0.0*u.Pa*u.s)
        self.opt_pen_depth = kwargs.get('opt_pen_depth', 0.0*u.nm)
        self.opt_ref_index = kwargs.get('opt_ref_index', 0.0+0.0j)
        self.opt_ref_index_per_strain = kwargs.get('opt_ref_index_per_strain', 0.0+0.0j)
        self.voigt_constant = kwargs.get('voigt_constant', 0.0+0.0j)
        self.heat_capacity = kwargs.get('heat_capacity', 0.0)
        self.therm_cond = kwargs.get('therm_cond', 0.0)
        self.lin_therm_exp = kwargs.get('lin_therm_exp', 0.0)
        self.sub_system_coupling = kwargs.get('sub_system_coupling', 0.0)

        if len(self.heat_capacity) == len(self.therm_cond) \
                == len(self.lin_therm_exp) == len(self.sub_system_coupling):
            self.num_sub_systems = len(self.heat_capacity)
        else:
            raise ValueError('Heat capacity, thermal conductivity, linear '
                             'thermal expansion, and subsystem coupling have not '
                             'the same number of elements!')

        self.eff_spin = kwargs.get('eff_spin', 0.0)
        if 'mf_exch_coupling' in kwargs:
            # an explicit exchange matrix, required for several sublattices,
            # from which the Curie temperature is derived
            self.mf_exch_coupling = kwargs['mf_exch_coupling']
        else:
            self.curie_temp = kwargs.get('curie_temp', 0.0*u.K)
        self.lamda = kwargs.get('lamda', 0.0)
        self.mag_moment = kwargs.get('mag_moment', 0.0*u.bohr_magneton)
        self.aniso_exponent = kwargs.get('aniso_exponent', 0.0)
        self.anisotropy = kwargs.get('anisotropy', [0.0, 0.0, 0.0]*u.J/u.m**3)
        self.exch_stiffness = kwargs.get('exch_stiffness', 0.0*u.J/u.m)
        self.mag_saturation = kwargs.get('mag_saturation', 0.0*u.J/u.T/u.m**3)
        self.gilbert_damping = kwargs.get('gilbert_damping', 0.0)
        self.inertial_time = kwargs.get('inertial_time', 0.0*u.s)
        self.magnetoelastic_coupling = kwargs.get('magnetoelastic_coupling', 0.0*u.J/u.m**3)
        self.exch_relax_rate = kwargs.get('exch_relax_rate', 0.0)
        # last, since the default is derived from the other sublattice properties
        self.concentration = kwargs.get('concentration', None)

    def __str__(self):
        """String representation of this class"""
        output = []
        try:
            output += [['area', '{:.4g~P}'.format(self.area.to('nm**2'))],
                       ['volume', '{:.4g~P}'.format(self.volume.to('nm**3'))]]
        except AttributeError:
            output += [['no area or volume set', '']]
        try:
            output += [['mass', '{:.4g~P}'.format(self.mass.to('kg'))],
                       ['mass per unit area', f'{self.mass_unit_area:.4g~P}'],
                       ['density', '{:.4g~P}'.format(self.density.to('kg/meter**3'))]]
        except AttributeError:
            output += [['no mass set', '']]
        output += [['roughness', '{:.4g~P}'.format(self.roughness.to('nm'))],
                   ['Debye Waller factor', ' m²\n'.join(self.deb_wal_fac_str) + ' m²'],
                   ['sound velocity', '{:.4g~P}'.format(self.sound_vel.to('meter/s'))],
                   ['spring constant', f'{self.spring_const * u.kg/u.s**2:.4g~P}'],
                   ['phonon damping', '{:.4g~P}'.format(self.phonon_damping.to('kg/s'))],
                   ['phonon viscosity', '{:.4g~P}'.format(self.phonon_viscosity.to('Pa*s'))],
                   ['opt. pen. depth', '{:.4g~P}'.format(self.opt_pen_depth.to('nm'))],
                   ['opt. refractive index', f'{self.opt_ref_index.real:.4f} \
                    + {self.opt_ref_index.imag:.4f}i'],
                   ['opt. ref. index/strain', f'{self.opt_ref_index_per_strain.real:.4f} \
                    + {self.opt_ref_index_per_strain.imag:.4f}i'],
                   ['Voigt constant', f'{complex(self.voigt_constant).real:.4g} \
                    + {complex(self.voigt_constant).imag:.4g}i'],
                   ['thermal conduct.', ' W/(m K)\n'.join(self.therm_cond_str) + ' W/(m K)'],
                   ['linear thermal expansion', '\n'.join(self.lin_therm_exp_str)],
                   ['heat capacity', ' J/(kg K)\n'.join(self.heat_capacity_str) + ' J/(kg K)'],
                   ['subsystem coupling', ' W/m³\n'.join(self.sub_system_coupling_str) + ' W/m³'],
                   ['number of sublattices', self.num_sublattices],
                   ['effective spin', self.eff_spin],
                   ['Curie temperature', '{:.4g~P}'.format(self.curie_temp.to('K'))],
                   ['mean-field exch. coupling', _format_quantity(
                       self.mf_exch_coupling.to('m**2*kg/s**2'))],
                   ['coupling to bath parameter', self.lamda],
                   ['atomic magnetic moment', _format_quantity(self.mag_moment.to(
                       'bohr_magneton'))],
                   ['uniaxial anisotropy exponent', self.aniso_exponent],
                   ['anisotropy', _format_quantity(self.anisotropy.to('J/m**3'))],
                   ['exchange stiffness', '{:.4g~P}'.format(self.exch_stiffness.to('J/m'))],
                   ['saturation magnetization', _format_quantity(
                       self.mag_saturation.to('J/T/m**3'))],
                   ['Gilbert damping', self.gilbert_damping],
                   ['inertial relaxation time', _format_quantity(self.inertial_time.to('fs'))],
                   ['magnetoelastic coupling', _format_quantity(
                       self.magnetoelastic_coupling.to('J/m**3'))],
                   ['exchange-relaxation rate', self.exch_relax_rate],
                   ['sublattice concentration', self.concentration]]

        return output

    def check_input(self, inputs, change_num_sub_systems=True):
        """check_input

        Checks the input and create a list of function handle strings with T as
        argument. Inputs can be strings, floats, ints, or pint quantities.

        Args:
            inputs (list[str, int, float, Quantity]): list of strings, int, floats,
                or Pint quantities.
            change_num_sub_systems (boolean, optional): wheather the number of
                sub-systems should be changed. Defaults to True.

        Returns:
            (tuple):
            - *output (list[@lambda])* - list of lambda functions.
            - *output_strs (list[str])* - list of string-representations.

        """
        output = []
        output_strs = []
        # if the input is not a list, we convert it to one
        if not isinstance(inputs, list):
            inputs = [inputs]
        # update number of subsystems
        K = self.num_sub_systems
        k = len(inputs)
        if k != K and change_num_sub_systems:
            print(f'Number of subsystems changed from {K:d} to {k:d}.')
            self.num_sub_systems = k

        # traverse each list element and convert it to a function handle
        for input in inputs:
            T = symbols('T')
            if isfunction(input):
                raise ValueError('Please use string representation of function!')
            elif isinstance(input, str):
                try:
                    # backwards compatibility for direct lambda definition
                    if ':' in input:
                        # strip lambda prefix
                        input = input.split(':')[1]
                    # backwards compatibility for []-indexing
                    input = input.replace('[', '_').replace(']', '')
                    # check for presence of indexing and use symarray as argument
                    if '_' in input:
                        T = symarray('T', k)
                        output.append(lambdify([T], input, modules='numpy'))
                    else:
                        output.append(lambdify(T, input, modules='numpy'))
                    output_strs.append(input.strip())
                except Exception as e:
                    print('String input for layer property ' + input + ' \
                        cannot be converted to function handle!')
                    print(e)
            elif isinstance(input, (int, float)):
                output.append(lambdify(T, input, modules='numpy'))
                output_strs.append(str(float(input)))
            elif isinstance(input, object):
                output.append(lambdify(T, input.to_base_units().magnitude, modules='numpy'))
                output_strs.append(str(float(input.to_base_units().magnitude)))
            else:
                raise ValueError('Layer property input has to be a single or '
                                 'list of numerics, Quantities, or function handle strings '
                                 'which can be converted into a lambda function!')

        return output, output_strs

    def check_input_expressions(self, inputs, change_num_sub_systems=True):
        """check_input_expressions

        Checks the input and creates a list of sympy expressions with T as
        argument. Inputs can be strings, floats, ints, or pint quantities.

        In contrast to ``check_input`` the parsing stops at the sympy
        expression, which is the single canonical representation of a material
        property. Both its string representation and its function handle are
        derived from it on the fly by ``expression_to_str`` and
        ``lambdify_expression``, respectively.

        Args:
            inputs (list[str, int, float, Quantity]): list of strings, int, floats,
                or Pint quantities.
            change_num_sub_systems (boolean, optional): wheather the number of
                sub-systems should be changed. Defaults to True.

        Returns:
            output (list[sympy.Expr]): list of sympy expressions.

        """
        output = []
        # if the input is not a list, we convert it to one
        if not isinstance(inputs, list):
            inputs = [inputs]
        # update number of subsystems
        K = self.num_sub_systems
        k = len(inputs)
        if k != K and change_num_sub_systems:
            print(f'Number of subsystems changed from {K:d} to {k:d}.')
            self.num_sub_systems = k

        # traverse each list element and convert it to a sympy expression
        for input in inputs:
            if isfunction(input):
                raise ValueError('Please use string representation of function!')
            elif isinstance(input, str):
                try:
                    # backwards compatibility for direct lambda definition
                    if ':' in input:
                        # strip lambda prefix
                        input = input.split(':')[1]
                    # backwards compatibility for []-indexing
                    input = input.replace('[', '_').replace(']', '')
                    output.append(sympify(input.strip()))
                except Exception as e:
                    # do not swallow the error: a partially filled list would
                    # only fail later on, with no hint at the actual cause
                    raise ValueError(f'The string input _{input.strip():s}_ of layer '
                                     f'_{self.id:s}_ cannot be converted into a sympy '
                                     'expression!') from e
            elif isinstance(input, (int, float)):
                output.append(sympify(str(float(input))))
            elif isinstance(input, object):
                output.append(sympify(str(float(input.to_base_units().magnitude))))
            else:
                raise ValueError('Layer property input has to be a single or '
                                 'list of numerics, Quantities, or function handle strings '
                                 'which can be converted into a lambda function!')

        return output

    def get_lambdified_property(self, property_name):
        """get_lambdified_property

        Returns the function handles of a material property, which are
        lambdified on the fly from the stored sympy expressions and are cached
        afterwards, since the lambdification is rather expensive.

        Args:
            property_name (str): name of the material property.

        Returns:
            functions (list[@lambda]): function handles of the material
            property.

        """
        cache = self.__dict__.setdefault('_lambdified', {})
        if property_name not in cache:
            expressions = getattr(self, '_' + property_name + '_exp')
            cache[property_name] = [lambdify_expression(expression, len(expressions))
                                    for expression in expressions]

        return cache[property_name]

    def clear_lambdified_property(self, property_name):
        """clear_lambdified_property

        Removes the cached function handles of a material property, which is
        required whenever the according sympy expressions have changed.

        Args:
            property_name (str): name of the material property.

        """
        self.__dict__.setdefault('_lambdified', {}).pop(property_name, None)

    def get_property_dict(self, **kwargs):
        """get_property_dict

        Returns a dictionary with all parameters. objects or dicts and
        objects are converted to strings. if a type is given, only these
        properties are returned.

        Args:
            **kwargs (list[str]): types of requested properties.

        Returns:
            R (dict): dictionary with requested properties.

        """
        # initialize input parser and define defaults and validators
        properties_by_types = {'heat': ['_thickness', '_mass_unit_area', '_density',
                                        '_opt_pen_depth', 'opt_ref_index',
                                        'therm_cond_str', 'heat_capacity_str',
                                        'int_heat_capacity_str', 'sub_system_coupling_str',
                                        'num_sub_systems'],
                               'phonon': ['num_sub_systems', 'int_lin_therm_exp_str', '_thickness',
                                          '_mass_unit_area', 'spring_const', '_phonon_damping',
                                          '_phonon_viscosity'],
                               'xray': ['num_atoms', '_area', '_mass', 'deb_wal_fac_str',
                                        '_thickness'],
                               'optical': ['_c_axis', '_opt_pen_depth', 'opt_ref_index',
                                           'opt_ref_index_per_strain', 'voigt_constant'],
                               'magnetic': ['_thickness', '_magnetization', 'magnetization',
                                            '_eff_spin', '_curie_temp', '_mf_exch_coupling',
                                            '_mag_moment', '_aniso_exponent', '_anisotropy',
                                            '_exch_stiffness', '_mag_saturation', '_lamda',
                                            '_gilbert_damping', '_inertial_time',
                                            '_magnetoelastic_coupling', '_exch_relax_rate',
                                            '_concentration'],
                               }

        types = (kwargs.get('types', 'all'))
        if type(types) is not list:
            types = [types]
        attrs = vars(self)
        R = {}
        for t in types:
            # define the property names by the given type
            if t == 'all':
                return attrs
            else:
                S = dict((key, value) for key, value in attrs.items()
                         if key in properties_by_types[t])
                # the string representations of the temperature-dependent
                # material properties are not stored as attributes but are
                # derived from the sympy expressions on the fly
                S.update(dict((key, getattr(self, key)) for key in properties_by_types[t]
                              if key in self.derived_properties))
                R.update(S)

        return R

    def get_acoustic_impedance(self):
        """get_acoustic_impedance

        Calculates the acoustic impedance.

        Returns:
            Z (float): acoustic impedance.

        """
        Z = np.sqrt(self.spring_const[0] * self.mass/self.area**2)
        return Z

    def set_ho_spring_constants(self, HO):
        """set_ho_spring_constants

        Set the higher orders of the spring constant for anharmonic
        phonon simulations.

        Args:
            HO (ndarray[float]): higher order spring constants.

        """
        # reset old higher order spring constants
        self.spring_const = np.delete(self.spring_const, np.r_[1:len(self.spring_const)])
        self.spring_const = np.hstack((self.spring_const, HO))

    def set_opt_pen_depth_from_ref_index(self, wavelength):
        """set_opt_pen_depth_from_ref_index

        Set the optical penetration depth from the optical referactive index
        for a given wavelength.

        Args:
            wavelength (Quantity): wavelength as Pint Quantitiy.

        """
        if np.imag(self.opt_ref_index) == 0:
            self.opt_pen_depth = Q_(np.inf, u.m)
        else:
            self.opt_pen_depth = wavelength/(4*np.pi*np.abs(np.imag(self.opt_ref_index)))

    def calc_spring_const(self):
        r"""calc_spring_const

        Calculates the spring constant of the layer from the mass per unit area,
        sound velocity and thickness

        .. math:: k = m \, \left(\frac{v}{c}\right)^2

        """
        try:
            self.spring_const[0] = (self._mass_unit_area * (self._sound_vel/self._thickness)**2)
        except AttributeError:
            # no mass set, yet
            self.spring_const[0] = 0

    def calc_mf_exchange_coupling(self):
        r"""calc_mf_exchange_coupling

        Calculate the mean-field exchange coupling constant of a
        single-sublattice layer from its Curie temperature

        .. math:: J = \frac{3 S}{S+1} k_B T_C

        For layers with several sublattices the exchange matrix must be given
        explicitly via ``mf_exch_coupling``, in which case the Curie
        temperature is derived from it instead, see
        :meth:`calc_curie_temp_from_exchange`. An explicitly set exchange
        matrix is never overwritten.

        """
        if getattr(self, '_mf_exch_explicit', False):
            return
        P = self.num_sublattices
        eff_spins = np.broadcast_to(self._eff_spin, (P,))
        try:
            curie_temp = self._curie_temp
        except AttributeError:
            # on initialization self._curie_temp is not yet set
            curie_temp = 0.0
        self._mf_exch_coupling = np.zeros((P, P))
        if P == 1:
            # the classical limit S -> inf of 3S/(S+1) is 3
            S = eff_spins[0]
            factor = 3.0 if np.isinf(S) else 3*S/(S + 1)
            J = factor*constants.k*curie_temp
            self._mf_exch_coupling[0, 0] = J if np.isfinite(J) else 0.0

    def calc_curie_temp_from_exchange(self):
        r"""calc_curie_temp_from_exchange

        Calculate the mean-field ordering (Curie) temperature of the coupled
        sublattices as the largest eigenvalue of the linearized
        self-consistent equations

        .. math:: k_B T_C = \max \mathrm{eig}\left(\frac{S_a+1}{3 S_a} J_{ab}\right)

        which reduces to :math:`T_C = \frac{S+1}{3 S k_B} J` for one sublattice.

        Returns:
            curie_temp (float): ordering temperature [K].

        """
        from ..simulations.kernels.mean_field import ordering_temperature
        P = self.num_sublattices
        return ordering_temperature(self._mf_exch_coupling, np.broadcast_to(self._eff_spin, (P,)))

    def sublattice_sign_pattern(self):
        r"""sublattice_sign_pattern

        Relative orientation of the sublattices in the mean-field ground
        state, given by the signs of the eigenvector of the largest eigenvalue
        of the linearized self-consistent equations. Antiferromagnetically
        coupled sublattices (negative off-diagonal exchange) are antiparallel.

        Returns:
            signs (ndarray[float]): +1 or -1 per sublattice.

        """
        from ..simulations.kernels.mean_field import sublattice_signs
        P = self.num_sublattices
        return sublattice_signs(self._mf_exch_coupling, np.broadcast_to(self._eff_spin, (P,)))

    @property
    def thickness(self):
        return Q_(self._thickness, u.meter).to('nm')

    @thickness.setter
    def thickness(self, thickness):
        self._thickness = thickness.to_base_units().magnitude

    @property
    def mass(self):
        return Q_(self._mass, u.kg)

    @mass.setter
    def mass(self, mass):
        self._mass = mass.to_base_units().magnitude

    @property
    def mass_unit_area(self):
        return Q_(self._mass_unit_area, u.kg)

    @mass_unit_area.setter
    def mass_unit_area(self, mass_unit_area):
        self._mass_unit_area = mass_unit_area.to_base_units().magnitude

    @property
    def density(self):
        return Q_(self._density, u.kg/u.m**3)

    @density.setter
    def density(self, density):
        self._density = density.to_base_units().magnitude

    @property
    def area(self):
        return Q_(self._area, u.m**2)

    @area.setter
    def area(self, area):
        self._area = area.to_base_units().magnitude

    @property
    def volume(self):
        return Q_(self._volume, u.m**3)

    @volume.setter
    def volume(self, volume):
        self._volume = volume.to_base_units().magnitude

    @property
    def deb_wal_fac(self):
        return self._deb_wal_fac

    @deb_wal_fac.setter
    def deb_wal_fac(self, deb_wal_fac):
        self._deb_wal_fac, self.deb_wal_fac_str = self.check_input(deb_wal_fac, False)

    @property
    def sound_vel(self):
        return Q_(self._sound_vel, u.m/u.s)

    @sound_vel.setter
    def sound_vel(self, sound_vel):
        # spring constants are (re)calculated on setting the sound velocity
        self._sound_vel = sound_vel.to_base_units().magnitude
        self.calc_spring_const()

    @property
    def phonon_damping(self):
        return Q_(self._phonon_damping, u.kg/u.s)

    @phonon_damping.setter
    def phonon_damping(self, phonon_damping):
        self._phonon_damping = phonon_damping.to_base_units().magnitude

    @property
    def phonon_viscosity(self):
        return Q_(self._phonon_viscosity, u.Pa*u.s)

    @phonon_viscosity.setter
    def phonon_viscosity(self, phonon_viscosity):
        self._phonon_viscosity = phonon_viscosity.to_base_units().magnitude

    @property
    def opt_pen_depth(self):
        return Q_(self._opt_pen_depth, u.meter).to('nanometer')

    @opt_pen_depth.setter
    def opt_pen_depth(self, opt_pen_depth):
        self._opt_pen_depth = opt_pen_depth.to_base_units().magnitude

    @property
    def roughness(self):
        return Q_(self._roughness, u.meter).to('nm')

    @roughness.setter
    def roughness(self, roughness):
        self._roughness = roughness.to_base_units().magnitude

    @property
    def heat_capacity(self):
        return self._heat_capacity

    @heat_capacity.setter
    def heat_capacity(self, heat_capacity):
        # the sympy expressions are the only stored representation
        self._heat_capacity_exp = self.check_input_expressions(heat_capacity)
        self.clear_lambdified_property('heat_capacity')
        # delete last anti-derivative
        self._int_heat_capacity = None
        # recalculate the anti-derivative
        self.int_heat_capacity

    @property
    def _heat_capacity(self):
        """On-the-fly lambdified function handles of the heat capacity."""
        return self.get_lambdified_property('heat_capacity')

    @property
    def heat_capacity_str(self):
        """On-the-fly string representation of the heat capacity."""
        return [expression_to_str(expression) for expression in self._heat_capacity_exp]

    @property
    def therm_cond(self):
        return self._therm_cond

    @therm_cond.setter
    def therm_cond(self, therm_cond):
        # the sympy expressions are the only stored representation
        self._therm_cond_exp = self.check_input_expressions(therm_cond)
        self.clear_lambdified_property('therm_cond')

    @property
    def _therm_cond(self):
        """On-the-fly lambdified function handles of the thermal conductivity."""
        return self.get_lambdified_property('therm_cond')

    @property
    def therm_cond_str(self):
        """On-the-fly string representation of the thermal conductivity."""
        return [expression_to_str(expression) for expression in self._therm_cond_exp]

    @property
    def int_heat_capacity(self):
        if hasattr(self, '_int_heat_capacity') and isinstance(self._int_heat_capacity, list):
            return self._int_heat_capacity
        else:
            self._int_heat_capacity = []
            self.int_heat_capacity_str = []
            T = symbols('T')
            for hc, hce in zip(self._heat_capacity, self._heat_capacity_exp):
                try:
                    integral = integrate(hce, T)
                    self._int_heat_capacity.append(lambdify(T, integral, modules='numpy'))
                    self.int_heat_capacity_str.append(expression_to_str(integral))
                except Exception:
                    warnings.warn('\nSympy\'s analytical integration of the heat capacity '
                                  'did not work.\n'
                                  'Just do it numerically with scipy.integrate.quad')
                    self._int_heat_capacity.append(
                        lambda T, hc=hc: quad(hc, 0, T, limit=10000)[0])
                    self.int_heat_capacity_str.append(
                        f'scipy.integrate.quad({expression_to_str(hce):s}, 0, T)[0]')

        return self._int_heat_capacity

    @int_heat_capacity.setter
    def int_heat_capacity(self, int_heat_capacity):
        self._int_heat_capacity, self.int_heat_capacity_str = self.check_input(
                int_heat_capacity)

    @property
    def lin_therm_exp(self):
        return self._lin_therm_exp

    @lin_therm_exp.setter
    def lin_therm_exp(self, lin_therm_exp):
        # (re)calculate the integrated linear thermal expansion coefficient
        self._lin_therm_exp, self.lin_therm_exp_str = self.check_input(lin_therm_exp)
        # delete last anti-derivative
        self._int_lin_therm_exp = None
        # recalculate the anti-derivative
        self.int_lin_therm_exp

    @property
    def int_lin_therm_exp(self):
        if hasattr(self, '_int_lin_therm_exp') and isinstance(self._int_lin_therm_exp, list):
            return self._int_lin_therm_exp
        else:
            self._int_lin_therm_exp = []
            self.int_lin_therm_exp_str = []
            T = symbols('T')
            for lte, ltes in zip(self.lin_therm_exp, self.lin_therm_exp_str):
                try:
                    integral = integrate(ltes, T)
                    self._int_lin_therm_exp.append(lambdify(T, integral, modules='numpy'))
                    self.int_lin_therm_exp_str.append(str(integral))
                except Exception:
                    warnings.warn('\nSympy\'s analytical integration of the linear thermal '
                                  'expansion did not work.\n'
                                  'Just do it numerically with scipy.integrate.quad')
                    self._int_lin_therm_exp.append(lambda T: quad(lte, 0, T, limit=10000)[0])
                    self.int_lin_therm_exp_str.append(f'scipy.integrate.quad({ltes:s}, 0, T)[0]')

        return self._int_lin_therm_exp

    @int_lin_therm_exp.setter
    def int_lin_therm_exp(self, int_lin_therm_exp):
        self._int_lin_therm_exp, self.int_lin_therm_exp_str = self.check_input(
                int_lin_therm_exp)

    @property
    def sub_system_coupling(self):
        return self._sub_system_coupling

    @sub_system_coupling.setter
    def sub_system_coupling(self, sub_system_coupling):
        # the sympy expressions are the only stored representation
        self._sub_system_coupling_exp = self.check_input_expressions(sub_system_coupling)
        self.clear_lambdified_property('sub_system_coupling')

    @property
    def _sub_system_coupling(self):
        """On-the-fly lambdified function handles of the sub-system coupling."""
        return self.get_lambdified_property('sub_system_coupling')

    @property
    def sub_system_coupling_str(self):
        """On-the-fly string representation of the sub-system coupling."""
        return [expression_to_str(expression)
                for expression in self._sub_system_coupling_exp]

    @property
    def num_sublattices(self):
        """Number of magnetic sublattices, the largest number of values given
        for any per-sublattice magnetic property."""
        sizes = [np.size(getattr(self, name)) for name in
                 ('_eff_spin', '_mag_moment', '_lamda', '_gilbert_damping', '_inertial_time',
                  '_mag_saturation', '_aniso_exponent')
                 if hasattr(self, name)]
        for name in ('_anisotropy', '_magnetoelastic_coupling'):
            if hasattr(self, name):
                sizes.append(np.shape(getattr(self, name))[0])
        return max(sizes) if sizes else 1

    def check_sublattices(self):
        """check_sublattices

        Checks that all per-sublattice magnetic properties have either one
        value or one value per sublattice.

        Returns:
            P (int): number of sublattices.

        """
        P = self.num_sublattices
        if not getattr(self, '_mf_exch_explicit', False) \
                and self._mf_exch_coupling.shape != (P, P):
            # sublattices were added after the exchange was derived
            self.calc_mf_exchange_coupling()
        if not getattr(self, '_concentration_explicit', False):
            # sublattices or the atom may have changed since the initialization
            self._concentration = self._derive_concentration()
        for name in ('_eff_spin', '_mag_moment', '_lamda', '_gilbert_damping', '_inertial_time',
                     '_mag_saturation', '_aniso_exponent', '_concentration'):
            if np.size(getattr(self, name)) not in (1, P):
                raise ValueError('The magnetic property _{:s}_ of layer _{:s}_ has {:d} values '
                                 'but the layer has {:d} sublattices!'.format(
                                     name.lstrip('_'), self.id, np.size(getattr(self, name)), P))
        if np.shape(self._anisotropy)[0] not in (1, P):
            raise ValueError(f'The anisotropy of layer _{self.id:s}_ must have one or {P:d} '
                             'vectors!')
        if np.shape(self._magnetoelastic_coupling)[0] not in (1, P):
            raise ValueError(f'The magnetoelastic coupling of layer _{self.id:s}_ must have one '
                             f'or {P:d} entries!')
        if self._mf_exch_coupling.shape != (P, P):
            raise ValueError(f'The mean-field exchange coupling of layer _{self.id:s}_ must be a '
                             f'{P:d}x{P:d} matrix!')
        return P

    @property
    def eff_spin(self):
        return scalar_or_array(self._eff_spin)

    @eff_spin.setter
    def eff_spin(self, eff_spin):
        self._eff_spin = sublattice_array(eff_spin, 'eff_spin')
        self.calc_mf_exchange_coupling()

    @property
    def curie_temp(self):
        return Q_(self._curie_temp, u.K)

    @curie_temp.setter
    def curie_temp(self, curie_temp):
        if getattr(self, '_mf_exch_explicit', False):
            warnings.warn(f'The Curie temperature of layer _{self.id:s}_ is derived from its '
                          'explicit '
                          'mean-field exchange matrix _mf_exch_coupling_ and cannot be set '
                          'directly - the value is ignored!')
            return
        self._curie_temp = float(curie_temp.to_base_units().magnitude)
        if self.num_sublattices > 1:
            warnings.warn('A layer with several sublattices needs an explicit mean-field '
                          'exchange matrix _mf_exch_coupling_, from which the Curie '
                          'temperature is derived!')
        self.calc_mf_exchange_coupling()

    @property
    def mf_exch_coupling(self):
        J = self._mf_exch_coupling
        if J.shape == (1, 1):
            J = J[0, 0]
        return Q_(J, u.m**2*u.kg/(u.s**2))

    @mf_exch_coupling.setter
    def mf_exch_coupling(self, mf_exch_coupling):
        r"""Mean-field exchange matrix :math:`J_{ab}` [J], where row :math:`a`
        holds the coupling constants of the field acting on sublattice
        :math:`a` due to sublattice :math:`b`. A scalar is the single-sublattice
        constant. Negative off-diagonal elements couple antiferromagnetically.
        The Curie temperature is derived from the matrix."""
        if isinstance(mf_exch_coupling, Q_):
            J = np.asarray(mf_exch_coupling.to_base_units().magnitude, dtype=float)
        else:
            J = np.asarray(mf_exch_coupling, dtype=float)
        if J.ndim == 0:
            J = J.reshape(1, 1)
        if J.ndim != 2 or J.shape[0] != J.shape[1]:
            raise ValueError('The mean-field exchange coupling must be a scalar or a square '
                             'PxP matrix with P being the number of sublattices!')
        self._mf_exch_coupling = J
        self._mf_exch_explicit = True
        self._curie_temp = self.calc_curie_temp_from_exchange()

    @property
    def lamda(self):
        return scalar_or_array(self._lamda)

    @lamda.setter
    def lamda(self, lamda):
        self._lamda = sublattice_array(lamda, 'lamda')

    @property
    def aniso_exponent(self):
        return scalar_or_array(self._aniso_exponent)

    @aniso_exponent.setter
    def aniso_exponent(self, aniso_exponent):
        self._aniso_exponent = sublattice_array(aniso_exponent, 'aniso_exponent')

    @property
    def mag_moment(self):
        return Q_(scalar_or_array(self._mag_moment), u.A*u.m**2).to('bohr_magneton')

    @mag_moment.setter
    def mag_moment(self, mag_moment):
        self._mag_moment = sublattice_array(mag_moment, 'mag_moment')

    @property
    def anisotropy(self):
        K = self._anisotropy
        if K.shape[0] == 1:
            K = K[0]
        return Q_(K, u.J/u.m**3)

    @anisotropy.setter
    def anisotropy(self, anisotropy):
        r"""Anisotropy vector :math:`(K_x, K_y, K_z)` [J/m³], one for all
        sublattices or one per sublattice as a :math:`P \times 3` array. A
        scalar sets :math:`K_x`."""
        if isinstance(anisotropy, Q_):
            K = np.asarray(anisotropy.to_base_units().magnitude, dtype=float)
        elif isinstance(anisotropy, (list, tuple)):
            K = np.array([[v.to_base_units().magnitude if isinstance(v, Q_) else v for v in row]
                          if isinstance(row, (list, tuple, np.ndarray, Q_)) else row
                          for row in anisotropy], dtype=float)
        else:
            K = np.asarray(anisotropy, dtype=float)
        if K.ndim == 0:
            K = np.array([[float(K), 0.0, 0.0]])
        elif K.ndim == 1:
            if K.size != 3:
                warnings.warn('Anisotropy must be a scalar or vector of length 3!')
                K = np.zeros(3)
            K = K.reshape(1, 3)
        elif K.ndim != 2 or K.shape[1] != 3:
            raise ValueError('Anisotropy must be a scalar, a vector of length 3 or a Px3 array '
                             'with P being the number of sublattices!')
        self._anisotropy = K

    @property
    def exch_stiffness(self):
        return Q_(self._exch_stiffness, u.J/u.m)

    @exch_stiffness.setter
    def exch_stiffness(self, exch_stiffness):
        self._exch_stiffness = np.zeros(3)
        try:
            if len(exch_stiffness) == 3:
                self._exch_stiffness = exch_stiffness.to_base_units().magnitude
            else:
                warnings.warn('Exchange stiffness must be a scalar or vector of length 3!')
        except TypeError:
            self._exch_stiffness[:] = exch_stiffness.to_base_units().magnitude

    @property
    def mag_saturation(self):
        return Q_(scalar_or_array(self._mag_saturation), u.J/u.T/u.m**3)

    @mag_saturation.setter
    def mag_saturation(self, mag_saturation):
        self._mag_saturation = sublattice_array(mag_saturation, 'mag_saturation')

    @property
    def gilbert_damping(self):
        return scalar_or_array(self._gilbert_damping)

    @gilbert_damping.setter
    def gilbert_damping(self, gilbert_damping):
        self._gilbert_damping = sublattice_array(gilbert_damping, 'gilbert_damping')

    @property
    def inertial_time(self):
        return Q_(scalar_or_array(self._inertial_time), u.s).to('fs')

    @inertial_time.setter
    def inertial_time(self, inertial_time):
        self._inertial_time = sublattice_array(inertial_time, 'inertial_time')

    @property
    def magnetoelastic_coupling(self):
        b = self._magnetoelastic_coupling
        if np.all(b[:, 0:2] == 0):
            # pure B_1 coupling to m_z - keep the scalar interface
            return Q_(scalar_or_array(b[:, 2]), u.J/u.m**3)
        return Q_(b, u.J/u.m**3)

    @magnetoelastic_coupling.setter
    def magnetoelastic_coupling(self, magnetoelastic_coupling):
        r"""Magnetoelastic coupling constants of the energy density

        .. math::

            F_\mathrm{me} = \epsilon_{zz} \sum_{k=x,y,z} b_k\, m_k^2

        of the out-of-plane strain :math:`\epsilon_{zz}` [J/m³]. A scalar or
        a one-dimensional list of one scalar per sublattice sets
        :math:`b_z = B_1` with :math:`b_x = b_y = 0`. A two-dimensional
        :math:`P \times 3` array sets the vector :math:`(b_x, b_y, b_z)` of
        every sublattice, e.g. ``[[-b, 0, b]]`` for a single sublattice."""
        if isinstance(magnetoelastic_coupling, Q_):
            b = np.asarray(magnetoelastic_coupling.to_base_units().magnitude, dtype=float)
        elif isinstance(magnetoelastic_coupling, (list, tuple)):
            b = np.array([[v.to_base_units().magnitude if isinstance(v, Q_) else v for v in row]
                          if isinstance(row, (list, tuple, np.ndarray, Q_))
                          else (row.to_base_units().magnitude if isinstance(row, Q_) else row)
                          for row in magnetoelastic_coupling], dtype=float)
        else:
            b = np.asarray(magnetoelastic_coupling, dtype=float)
        if b.ndim <= 1:
            bz = sublattice_array(b, 'magnetoelastic_coupling')
            b = np.zeros((len(bz), 3))
            b[:, 2] = bz
        elif b.ndim != 2 or b.shape[1] != 3 or b.shape[0] == 0:
            raise ValueError('The magnetoelastic coupling must be a scalar, a list of one '
                             'scalar per sublattice or a Px3 array with P being the number of '
                             'sublattices!')
        self._magnetoelastic_coupling = b

    @property
    def exch_relax_rate(self):
        r"""Dimensionless inter-sublattice exchange-relaxation rate
        :math:`\lambda_\mathrm{ex}` of the layer, one value for the whole
        layer rather than per sublattice, since it parametrizes the coupling
        *between* its sublattices. Zero (default) disables the torque; it
        only has an effect for a layer with two or more sublattices and the
        ``mfa`` :class:`~udkm1Dsim.simulations.magnetization.LLB` formulation,
        see :func:`calc_exchange_relaxation_torque
        <udkm1Dsim.simulations.kernels.magnetization_scipy.calc_exchange_relaxation_torque>`."""
        return self._exch_relax_rate

    @exch_relax_rate.setter
    def exch_relax_rate(self, exch_relax_rate):
        self._exch_relax_rate = float(exch_relax_rate)

    @property
    def concentration(self):
        r"""Concentrations :math:`x_a` of the magnetic sublattices, which
        enter the exchange-relaxation torque of the extended LLB. Without an
        explicit value they are the fractions of the constituents of an
        :class:`~udkm1Dsim.structures.atoms.AtomMixed` with one constituent
        per sublattice, and :math:`1/P` otherwise."""
        return scalar_or_array(self._concentration)

    @concentration.setter
    def concentration(self, concentration):
        if concentration is None:
            self._concentration_explicit = False
            self._concentration = self._derive_concentration()
        else:
            self._concentration_explicit = True
            self._concentration = sublattice_array(concentration, 'concentration')

    def _derive_concentration(self):
        """_derive_concentration

        Default concentrations of the sublattices: the fractions of the
        constituents of a mixed atom with one constituent per sublattice,
        otherwise equal concentrations.

        Returns:
            concentration (ndarray[float]): concentrations of the sublattices.

        """
        P = self.num_sublattices
        atom = getattr(self, '_atom', None)
        if isinstance(atom, AtomMixed) and atom.num_atoms == P:
            return np.array([atom.atoms[a][1] for a in range(P)], dtype=float)
        return np.full(P, 1.0/P)


class Vacuum(Layer):
    def __init__(self, thickness=1*u.nm, **kwargs):
        self.thickness = thickness
        self.density = 0.0*u.kg/u.m**3
        self.area = 1.0*u.angstrom**2  # set as unit area
        self.volume = self.area*self.thickness
        self.mass = 0*u.kg
        self.mass_unit_area = self.mass
        super().__init__('vacuum', 'vacuum', opt_ref_index=1+0.0j)

    def __str__(self):
        """String representation of this class"""
        return f'Vacuum layer of thickness: {self.thickness:.4g~P}'


class AmorphousLayer(Layer):
    r"""AmorphousLayer

    Representation of amorphous layers containing an Atom or AtomMixed.

    Args:
        id (str): id of the layer.
        name (str): name of layer.
        thickness (float): thickness of the layer.
        density (float): density of the layer.

    Keyword Args:
        atom (object): Atom or AtomMixed in the layer.
        roughness (float): gaussian width of the top roughness of a layer.
        deb_wal_fac (float): Debye Waller factor.
        sound_vel (float): sound velocity.
        phonon_damping (float): phonon damping.
        roughness (float): gaussian width of the top roughness of a layer.
        opt_pen_depth (float): optical penetration depth.
        opt_ref_index (float): refractive index.
        opt_ref_index_per_strain (float): change of refractive index per
           strain.
        heat_capacity (float): heat capacity.
        therm_cond (float): thermal conductivity.
        lin_therm_exp (float): linear thermal expansion.
        sub_system_coupling (float): sub-system coupling.

    Attributes:
        id (str): id of the layer.
        name (str): name of the layer.
        thickness (float): thickness of the layer [m].
        mass (float): mass of the layer [kg].
        mass_unit_area (float): mass of layer normalized to unit area of 1 Å² [kg].
        density (float): density of the layer [kg/m³].
        area (float): area of layer [m²].
        volume (float): volume of layer [m³].
        roughness (float): gaussian width of the top roughness of a layer [m].
        deb_wal_fac (list[@lambda]): list of T-dependent Debye-Waller factors
            `\langle u^2\rangle` [m²].
        sound_vel (float): longitudinal sound velocity in the layer [m/s].
        spring_const (ndarray[float]): spring constant of the layer [kg/s²]
            and higher orders.
        phonon_damping (float): damping constant of phonon propagation [kg/s].
        phonon_viscosity (float): longitudinal viscosity :math:`\eta` of the
            strain rate :math:`\sigma = \eta\,\dot{\epsilon}` [Pa s].
        opt_pen_depth (float): optical penetration depth of the layer [m].
        opt_ref_index (ndarray[float]): optical refractive index - real
           and imagenary part :math:`n + i\kappa`.
        opt_ref_index_per_strain (ndarray[float]): optical refractive
           index change per strain - real and imagenary part
           :math:`\frac{d n}{d \eta} + i\frac{d \kappa}{d \eta}`.
        therm_cond (list[@lambda]): list of HANDLES T-dependent thermal
           conductivity [W/(m K)].
        lin_therm_exp (list[@lambda]): list of T-dependent linear thermal
           expansion coefficient (relative).
        int_lin_therm_exp (list[@lambda]): list of T-dependent integrated
           linear thermal expansion coefficient.
        heat_capacity (list[@lambda]): list of T-dependent heat capacity
           function [J/(kg K)].
        int_heat_capacity (list[@lambda]): list of T-dependent integrated heat
           capacity function.
        sub_system_coupling (list[@lambda]): list of of coupling functions of
           different subsystems [W/m³].
        num_sub_systems (int): number of subsystems for heat and phonons
           (electrons, lattice, spins, ...).
        eff_spin (float): effective spin.
        curie_temp (float): Curie temperature [K].
        mf_exch_coupling (float): mean field exchange coupling constant [m²kg/s²].
        lamda (float): intrinsic coupling to bath parameter.
        mag_moment (float): atomic magnetic moment [mu_Bohr].
        aniso_exponent(ndarray[float]): exponent of T-dependence uniaxial
            anisotropy.
        anisotropy (float): anisotropy at T=0 K [J/m³] as x,y,z component vector.
        exch_stiffness (float): exchange stiffness at T=0 K [J/m].
        mag_saturation (float): saturation magnetization at 0 K [J/T/m³].
        gilbert_damping (float): Gilbert damping parameter of the LLG.
        inertial_time (float): inertial relaxation time of the inertial LLG [s].
        magnetoelastic_coupling (float, ndarray[float]): magnetoelastic
            coupling constants at T=0 K [J/m³] of the energy density
            :math:`\epsilon_{zz}\sum_k b_k m_k^2`. A scalar (or one scalar
            per sublattice) is :math:`b_z = B_1`, a vector
            :math:`(b_x, b_y, b_z)` per sublattice is given as
            :math:`P \times 3` array.
        exch_relax_rate (float): dimensionless inter-sublattice
            exchange-relaxation rate :math:`\lambda_\mathrm{ex}`.
        concentration (ndarray[float]): concentrations of the sublattices.
        magnetization (dict[float]): magnetization amplitude, phi and
           gamma angle inherited from the atom.
        atom (object): Atom or AtomMixed in the layer.

    """

    def __init__(self, id, name, thickness, density, **kwargs):
        self.thickness = thickness
        self.density = density
        self.area = 1.0*u.angstrom**2  # set as unit area
        self.volume = self.area*self.thickness
        self.mass = self.density*self.volume
        self.mass_unit_area = self.mass
        self.atom = kwargs.get('atom', [])
        super().__init__(id, name, **kwargs)

    def __str__(self):
        """String representation of this class"""
        output = [['id', self.id],
                  ['name', self.name],
                  ['thickness', f'{self.thickness:.4g~P}'],
                  ]
        output += super().__str__()

        try:
            output += [['atom', self.atom.name],
                       ['magnetization', ''],
                       ['amplitude', self.magnetization['amplitude']],
                       ['phi [°]', '{:.4g~P}'.format(self.magnetization['phi'].to('deg'))],
                       ['gamma [°]', '{:.4g~P}'.format(self.magnetization['gamma'].to('deg'))], ]
        except AttributeError:
            output += [['no atom set', '']]

        class_str = 'Amorphous layer with the following properties\n\n'
        class_str += tabulate(output, headers=['parameter', 'value'], tablefmt='rst',
                              colalign=('right',), floatfmt=('.2f', '.2f'))
        return class_str

    @property
    def atom(self):
        return self._atom

    @atom.setter
    def atom(self, atom):
        if atom == []:  # no atom is set
            self.magnetization = {'amplitude': 0,
                                  'phi': 0*u.deg,
                                  'gamma': 0*u.deg,
                                  }
            return

        if not isinstance(atom, (Atom, AtomMixed)):
            raise TypeError('Class '
                            + type(atom).__name__
                            + ' is no possible atom of an amorphous layer. '
                            + 'Only Atom and AtomMixed are allowed!')
        self._atom = atom
        self.magnetization = {'amplitude': atom.mag_amplitude,
                              'phi': atom.mag_phi,
                              'gamma': atom.mag_gamma,
                              }

    @property
    def magnetization(self):
        return {'amplitude': self._magnetization['amplitude'],
                'phi': Q_(self._magnetization['phi'], u.rad).to('deg'),
                'gamma': Q_(self._magnetization['gamma'], u.rad).to('deg')
                }

    @magnetization.setter
    def magnetization(self, magnetization):
        self._magnetization = {'amplitude': magnetization['amplitude'],
                               'phi': magnetization['phi'].to_base_units().magnitude,
                               'gamma': magnetization['gamma'].to_base_units().magnitude
                               }


class UnitCell(Layer):
    r"""UnitCell

    Representation of unit cells made of one or multiple Atom or AtomMixed
    instances at defined positions.

    Args:
        id (str): id of the UnitCell.
        name (str): name of the UnitCell.
        c_axis (float): c-axis of the UnitCell.

    Keyword Args:
        a_axis (float): a-axis of the UnitCell.
        b_axis (float): b-axis of the UnitCell.
        deb_wal_fac (float): Debye Waller factor.
        sound_vel (float): sound velocity.
        phonon_damping (float): phonon damping.
        roughness (float): gaussian width of the top roughness of a layer.
        opt_pen_depth (float): optical penetration depth.
        opt_ref_index (float): refractive index.
        opt_ref_index_per_strain (float): change of refractive index per
           strain.
        heat_capacity (float): heat capacity.
        therm_cond (float): thermal conductivity.
        lin_therm_exp (float): linear thermal expansion.
        sub_system_coupling (float): sub-system coupling.

    Attributes:
        id (str): id of the layer.
        name (str): name of the layer.
        c_axis (float): out-of-plane c-axis [m].
        a_axis (float): in-plane a-axis [m].
        b_axis (float): in-plane b-axis [m].
        thickness (float): thickness of the layer [m].
        mass (float): mass of the layer [kg].
        mass_unit_area (float): mass of layer normalized to unit area of 1 Å² [kg].
        density (float): density of the layer [kg/m³].
        area (float): area of layer [m²].
        volume (float): volume of layer [m³].
        roughness (float): gaussian width of the top roughness of a layer [m].
        deb_wal_fac (list[@lambda]): list of T-dependent Debye-Waller factors
            `\langle u^2\rangle` [m²].
        sound_vel (float): longitudinal sound velocity in the layer [m/s].
        spring_const (ndarray[float]): spring constant of the layer [kg/s²]
            and higher orders.
        phonon_damping (float): damping constant of phonon propagation [kg/s].
        phonon_viscosity (float): longitudinal viscosity :math:`\eta` of the
            strain rate :math:`\sigma = \eta\,\dot{\epsilon}` [Pa s].
        opt_pen_depth (float): optical penetration depth of the layer [m].
        opt_ref_index (ndarray[float]): optical refractive index - real
           and imagenary part :math:`n + i\kappa`.
        opt_ref_index_per_strain (ndarray[float]): optical refractive
           index change per strain - real and imagenary part
           :math:`\frac{d n}{d \eta} + i\frac{d \kappa}{d \eta}`.
        therm_cond (list[@lambda]): list of HANDLES T-dependent thermal
           conductivity [W/(m K)].
        lin_therm_exp (list[@lambda]): list of T-dependent linear thermal
           expansion coefficient (relative).
        int_lin_therm_exp (list[@lambda]): list of T-dependent integrated
           linear thermal expansion coefficient.
        heat_capacity (list[@lambda]): list of T-dependent heat capacity
           function [J/(kg K)].
        int_heat_capacity (list[@lambda]): list of T-dependent integrated heat
           capacity function.
        sub_system_coupling (list[@lambda]): list of of coupling functions of
           different subsystems [W/m³].
        num_sub_systems (int): number of subsystems for heat and phonons
           (electrons, lattice, spins, ...).
        atoms (list[atom, @lambda]): list of atoms and function handle
           for strain dependent displacement.
        num_atoms (int): number of atoms in unit cell.
        eff_spin (float): effective spin.
        curie_temp (float): Curie temperature [K].
        mf_exch_coupling (float): mean field exchange coupling constant [m²kg/s²].
        lamda (float): intrinsic coupling to bath parameter.
        mag_moment (float): atomic magnetic moment [mu_Bohr].
        aniso_exponent(ndarray[float]): exponent of T-dependence uniaxial
            anisotropy.
        anisotropy (float): anisotropy at T=0 K [J/m³] as x,y,z component vector.
        exch_stiffness (float): exchange stiffness at T=0 K [J/m].
        mag_saturation (float): saturation magnetization at 0 K [J/T/m³].
        gilbert_damping (float): Gilbert damping parameter of the LLG.
        inertial_time (float): inertial relaxation time of the inertial LLG [s].
        magnetoelastic_coupling (float, ndarray[float]): magnetoelastic
            coupling constants at T=0 K [J/m³] of the energy density
            :math:`\epsilon_{zz}\sum_k b_k m_k^2`. A scalar (or one scalar
            per sublattice) is :math:`b_z = B_1`, a vector
            :math:`(b_x, b_y, b_z)` per sublattice is given as
            :math:`P \times 3` array.
        exch_relax_rate (float): dimensionless inter-sublattice
            exchange-relaxation rate :math:`\lambda_\mathrm{ex}`.
        concentration (ndarray[float]): concentrations of the sublattices.
        magnetization (list[float]): magnetization amplitudes, phi, and
           gamma angle of each atom in the unit cell.

    """

    def __init__(self, id, name, c_axis, **kwargs):
        self.c_axis = c_axis
        self.thickness = c_axis
        self.a_axis = kwargs.get('a_axis', self.c_axis)
        self.b_axis = kwargs.get('b_axis', self.a_axis)
        self.mass = 0.0*u.kg
        self.mass_unit_area = 0.0*u.kg
        self.density = 0.0*u.kg/u.m**2

        super().__init__(id, name, **kwargs)

        self.area = self.a_axis * self.b_axis
        self.volume = self.area * self.c_axis
        self.atoms = []
        self.num_atoms = 0
        self.magnetization = []

    def __str__(self):
        """String representation of this class"""
        output = [['id', self.id],
                  ['name', self.name],
                  ['a-axis', '{:.4g~P}'.format(self.a_axis.to('nm'))],
                  ['b-axis', '{:.4g~P}'.format(self.b_axis.to('nm'))],
                  ['c-axis', '{:.4g~P}'.format(self.c_axis.to('nm'))],
                  ['area', '{:.4g~P}'.format(self.area.to('nm**2'))],
                  ['volume', '{:.4g~P}'.format(self.volume.to('nm**3'))],
                  ['mass', '{:.4g~P}'.format(self.mass.to('kg'))],
                  ['mass per unit area', f'{self.mass_unit_area:.4g~P}'],
                  ]
        output += super().__str__()

        class_str = 'Unit Cell with the following properties\n\n'
        class_str += tabulate(output, headers=['parameter', 'value'], tablefmt='rst',
                              colalign=('right',), floatfmt=('.2f', '.2f'))
        class_str += '\n\n' + str(self.num_atoms) + ' Constituents:\n'

        atoms_str = []
        for i in range(self.num_atoms):
            atoms_str.append([self.atoms[i][0].name,
                              f'{self.atoms[i][1](0):0.2f}',
                              self.atoms[i][2],
                              '',
                              self.atoms[i][0].mag_amplitude,
                              self.atoms[i][0].mag_phi.to('deg').magnitude,
                              self.atoms[i][0].mag_gamma.to('deg').magnitude,
                              ])
        class_str += tabulate(atoms_str, headers=['atom', 'position', 'position function',
                                                  'magn.', 'amplitude', 'phi [°]', 'gamma [°]'],
                              tablefmt='rst')
        return class_str

    def visualize(self, block=True, **kwargs):
        """visualize

        Allows for 3D presentation of unit cell by allow for a & b
        coordinate of atoms.

        Todo:
            use the avogadro project as plugin
        Todo:
            create unit cell from CIF file e.g. by xrayutilities plugin.
        Todo:
            visualize magnetization per atom

        Args:
            **kwargs (str): strain for manipulating unit cell visualization.

        """
        import matplotlib.pyplot as plt
        from matplotlib import colormaps

        strain = kwargs.get('strain', 0)

        colors = [colormaps['Set3'](x) for x in np.linspace(0, 1, self.num_atoms)]
        atom_ids = self.get_atom_ids()

        plt.figure()
        atoms_plotted = np.zeros_like(atom_ids)
        for j in range(self.num_atoms):
            if not atoms_plotted[atom_ids.index(self.atoms[j][0].id)]:
                label = self.atoms[j][0].id
                atoms_plotted[atom_ids.index(self.atoms[j][0].id)] = True
                plt.plot(1+j, self.atoms[j][1](strain), 'o',
                         markersize=10,
                         markeredgecolor=[0, 0, 0],
                         markerfacecolor=colors[atom_ids.index(self.atoms[j][0].id)],
                         label=label)
            else:
                label = '_nolegend_'
                plt.plot(1+j, self.atoms[j][1](strain), 'o',
                         markersize=10,
                         markeredgecolor=[0, 0, 0],
                         markerfacecolor=colors[atom_ids.index(self.atoms[j][0].id)],
                         label=label)

        plt.axis([0.1, self.num_atoms+0.9, -0.1, (1.1+strain)])
        plt.grid(True)

        plt.title(f'Strain: {strain:0.2f}%')
        plt.ylabel('relative Position')
        plt.xlabel('# Atoms')
        plt.legend()
        plt.show(block=block)

    def add_atom(self, atom, position):
        r"""add_atom

        Adds an AtomBase/AtomMixed at a relative position of the unit cell.

        Sort the list of atoms by the position at zero strain.

        Update the mass, density and spring constant of the unit cell
        automatically:

        .. math:: \kappa = m \cdot (v_s / c)^2

        Args:
            atom (Atom, AtomMixed): Atom or AtomMixed added to unit cell.
            position (float): relative position within unit cel [0 .. 1].

        """
        s = symbols('s')
        position_str = ''
        # test the input type of the position
        if isfunction(position):
            raise ValueError('Please use string representation of function!')
        elif isinstance(position, str):
            try:
                # backwards compatibility for direct lambda definition
                if ':' in position:
                    # strip lambda prefix
                    position = position.split(':')[1]
                position_str = position.strip()
                position = lambdify(s, position, modules='numpy')
            except Exception as e:
                print('String input for unit cell property ' + position + ' \
                    cannot be converted to function handle!')
                print(e)
        elif isinstance(position, (int, float)):
            position_str = str(position) + '*(1+s)'
            position = lambdify(s, position_str, modules='numpy')
        else:
            raise ValueError('Atom position input has to be a scalar, or string'
                             'which can be converted into a lambda function!')

        # add the atom at the end of the array
        self.atoms.append([atom, position, position_str])
        # sort list of atoms by position at zero strain
        self.atoms.sort(key=lambda x: x[1](0))
        # increase the number of atoms
        self.num_atoms = self.num_atoms + 1

        self.magnetization.append([atom.mag_amplitude, atom.mag_phi, atom.mag_gamma])

        self.mass = 0*u.kg
        for i in range(self.num_atoms):
            self.mass = self.mass + self.atoms[i][0].mass

        self.density = self.mass / self.volume
        # set mass per unit area
        self.mass_unit_area = self.mass * 1*u.angstrom**2 / self.area
        self.calc_spring_const()

    def add_multiple_atoms(self, atom, position, Nb):
        """add_multiple_atoms

        Adds multiple AtomBase/AtomMixed at a relative position of the
        unit cell.

        Args:
            atom (Atom, AtomMixed): Atom or AtomMixed added to unit cell.
            position (float): relative position within unit cel [0 .. 1].
            Nb (int): repetition of atoms.

        """
        for _ in range(int(Nb)):
            self.add_atom(atom, position)

    def get_atom_ids(self):
        """get_atom_ids

        Provides a list of atom ids within the unit cell.

        Returns:
            ids (list[str]): list of atom ids within unit cell

        """
        ids = []
        for i in range(self.num_atoms):
            if self.atoms[i][0].id not in ids:
                ids.append(self.atoms[i][0].id)

        return ids

    def get_atom_positions(self, *args):
        """get_atom_positions

        Calculates the relative positions of the atoms in the unit cell

        Returns:
            res (ndarray[float]): relative postion of the atoms within the unit
            cell.

        """
        if args:
            strain = float(np.asarray(args[0]).item())
        else:
            strain = 0.

        res = np.zeros([self.num_atoms])
        for i, atom in enumerate(self.atoms):
            res[i] = atom[1](strain)

        return res

    @property
    def a_axis(self):
        return Q_(self._a_axis, u.meter).to('nm')

    @a_axis.setter
    def a_axis(self, a_axis):
        self._a_axis = a_axis.to_base_units().magnitude

    @property
    def b_axis(self):
        return Q_(self._b_axis, u.meter).to('nm')

    @b_axis.setter
    def b_axis(self, b_axis):
        self._b_axis = b_axis.to_base_units().magnitude

    @property
    def c_axis(self):
        return Q_(self._c_axis, u.meter).to('nm')

    @c_axis.setter
    def c_axis(self, c_axis):
        self._c_axis = c_axis.to_base_units().magnitude
