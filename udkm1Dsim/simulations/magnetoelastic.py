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

__all__ = ['MagnetoElastic']

__docformat__ = 'restructuredtext'

from os import path
from time import time

import numpy as np

from ..helpers import make_hash_md5
from .kernels import magnetization_scipy as mag_kernel
from .kernels import magnetoelastic_scipy as kernel
from .kernels import phonon_scipy as phonon_kernel
from .magnetization import LLB, Magnetization
from .phonons import PhononNum
from .simulation import Simulation


class MagnetoElastic(Simulation):
    r"""MagnetoElastic

    Coupled simulation of the magnetization and lattice dynamics with the
    magnetoelastic interaction acting in **both directions**.

    The one-way approach of first calculating the ``strain_map`` with
    :class:`~udkm1Dsim.simulations.phonons.PhononNum` and then feeding it
    into a :class:`~udkm1Dsim.simulations.magnetization.Magnetization`
    simulation describes the action of the lattice on the magnetization only.
    Here the linear chain of masses and springs and the magnetization of the
    given ``magnetization`` simulation (:class:`~.magnetization.LLG`,
    :class:`~.magnetization.iLLG` or :class:`~.magnetization.LLB`) are
    integrated together, see
    :mod:`~udkm1Dsim.simulations.kernels.magnetoelastic_scipy`:

    * the current strain :math:`\epsilon_{zz}(z, t)` of the chain enters the
      :func:`magnetoelastic field
      <udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_field>`
      of the energy density :math:`F_\mathrm{me} = \epsilon_{zz}\sum_k b_k
      m_k^2` with the ``magnetoelastic_coupling`` :math:`(b_x, b_y, b_z)` of
      the layers,
    * the change of the :func:`magnetoelastic stress
      <udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_stress>`
      :math:`\sigma_\mathrm{me} = \partial F_\mathrm{me}/\partial
      \epsilon_{zz}` with respect to the initial state drives the chain in
      addition to the thermal stress,

    .. math::

        \rho\, \ddot{u} = \frac{\partial}{\partial z}\left(C\,\epsilon_{zz}
            + \eta\,\dot{\epsilon}_{zz} - \sigma_\mathrm{heat}
            + \Delta\sigma_\mathrm{me}(\mathbf{m})\right)

    with the ``phonon_viscosity`` :math:`\eta` of the layers. Field and
    stress derive from the same energy, so that the coupled dynamics conserve
    the total energy without damping. Energy that the magnetization hands to
    the lattice is radiated as sound or dissipated by the damping and
    viscosity of the lattice. This *direct* magnetoelastic damping of
    :cite:t:`suhl1998` - scaling with the square of the coupling - and its
    memory, i.e. the retardation of the strain response, follow from the
    simulation instead of entering an enlarged Gilbert damping, as in the
    one-way description of the strain-driven magnetization dynamics of
    magnetostrictive TbFe\ :sub:`2` by :cite:t:`walz2025`. With the
    interlayer exchange of the magnetization the depth-dependent tilting and
    the resulting standing spin waves are included as well.

    If the ``only_heat`` flag of the ``phonon`` simulation is set, the
    lattice follows the magnetization quasi-statically instead: the strain of
    every layer is its free thermal expansion plus the magnetostriction
    :math:`-\Delta\sigma_\mathrm{me}/C` with :math:`C = \rho v^2`.

    The thermal stresses, masses and spring constants are taken from the
    ``phonon`` simulation, the model, its parameters and the
    ``temp_sub_system`` from the ``magnetization`` simulation. The coupled
    system is always integrated by ``scipy``, the backends of the two
    simulations are not used.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.
        phonon (PhononNum): numerical phonon simulation of the structure.
        magnetization (Magnetization): LLG, iLLG or LLB simulation of the
            structure.

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        back_action (boolean): whether the magnetization acts on the lattice.
            Defaults to True, False gives the one-way coupling.

    Attributes:
        S (Structure): sample structure to calculate simulations on.
        force_recalc (boolean): force recalculation of results.
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        phonon (PhononNum): numerical phonon simulation.
        magnetization (Magnetization): magnetization simulation.
        back_action (boolean): whether the magnetization acts on the lattice.
        ode_options (dict): options for scipy solve_ivp ode solver of the
            coupled system. The shifts of the layers are integrated in
            picometers and their velocities in m/s.
        backend_options (dict): ``method`` - ``rk45`` (adaptive ``solve_ivp``,
            default) or ``rk4`` (fixed step) - and ``max_step`` of ``rk4``
            [s].

    """

    def __init__(self, S, force_recalc, phonon, magnetization, **kwargs):
        super().__init__(S, force_recalc, **kwargs)
        if not isinstance(phonon, PhononNum):
            raise TypeError('phonon must be a PhononNum simulation!')
        if not isinstance(magnetization, Magnetization) or magnetization.model is None:
            raise TypeError('magnetization must be a LLG, iLLG or LLB simulation!')
        if phonon.S is not S or magnetization.S is not S:
            raise ValueError('The phonon and magnetization simulations must share the '
                             'structure S!')
        self.phonon = phonon
        self.magnetization = magnetization
        self.back_action = kwargs.get('back_action', True)
        self.ode_options = {
            'method': 'RK45',
            'first_step': None,
            'max_step': np.inf,
            'rtol': 1e-4,
            'atol': 1e-6,
            }
        self.backend_options = {
            'method': 'rk45',
            'max_step': None,
            }

    def __str__(self, output=[]):
        """String representation of this class"""
        output = [['magnetization model', type(self.magnetization).__name__],
                  ['quasi-static lattice', self.phonon.only_heat],
                  ['back action', self.back_action],
                  ] + output
        class_str = 'Magnetoelastic simulation properties:\n\n'
        class_str += super().__str__(output)
        return class_str

    def get_hash(self, delays, temp_map, delta_temp_map, **kwargs):
        """get_hash

        Calculates an unique hash given by the delays, the temperature maps,
        the options of the magnetization model as well as the sample structure
        hash for the relevant lattice and magnetic parameters.

        Args:
            delays (ndarray[float]): delay grid for the simulation.
            temp_map (ndarray[float]): spatio-temporal temperature profile.
            delta_temp_map (ndarray[float]): spatio-temporal temperature
                difference profile.
            **kwargs (optional): options of the magnetization model.

        Returns:
            hash (str): unique hash.

        """
        param = [type(self.magnetization).__name__, self.magnetization.model,
                 self.magnetization._hash_params(), self.phonon.only_heat, self.back_action,
                 delays]
        for value in (temp_map, delta_temp_map):
            if value is not None and np.size(value) > 1e6:
                value = np.asarray(value).flatten()[0:1000000]
            param.append(value)
        for key in sorted(kwargs):
            param.append([key, kwargs[key]])
        return self.S.get_hash(types=['phonon', 'magnetic']) + '_' + make_hash_md5(param)

    def get_maps(self, delays, temp_map, delta_temp_map, **kwargs):
        r"""get_maps

        Returns the coupled ``strain_map``, the net and the sublattice
        ``magnetization_map`` and the magnetoelastic ``stress_map``, see
        :meth:`calc_maps`. The results are cached using an unique hash of the
        sample and the simulation parameters.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            temp_map (ndarray[float]): spatio-temporal temperature map.
            delta_temp_map (ndarray[float]): spatio-temporal differential
                temperature map.
            **kwargs (optional): inputs of the magnetization model, e.g.
                ``H_ext``, ``init_mag``, ``mag_norm_map`` or
                ``exchange_relaxation``.

        Returns:
            (tuple):
            - *strain_map (ndarray[float])* - strain map :math:`M \times L`.
            - *magnetization_map (ndarray[float])* - polar net magnetization
              map :math:`M \times L \times 3`.
            - *sublattice_map (ndarray[float])* - polar sublattice
              magnetization map :math:`M \times L \times P \times 3`.
            - *stress_map (ndarray[float])* - magnetoelastic stress change
              :math:`M \times L` [Pa].

        """
        filename = 'magnetoelastic_maps_' \
                   + self.get_hash(delays, temp_map, delta_temp_map, **kwargs) + '.npz'
        full_filename = path.abspath(path.join(self.cache_dir, filename))
        names = ['strain_map', 'magnetization_map', 'sublattice_map', 'stress_map']
        if path.exists(full_filename) and not self.force_recalc:
            tmp = np.load(full_filename)
            self.disp_message('_magnetoelastic_maps_ loaded from file:\n\t' + filename)
            return tuple(tmp[name] for name in names)

        result = self.calc_maps(delays, temp_map, delta_temp_map, **kwargs)
        maps = tuple(result[name] for name in names)
        self.save(full_filename, dict(zip(names, maps)), '_magnetoelastic_maps_')
        return maps

    def calc_maps(self, delays, temp_map, delta_temp_map, **kwargs):
        r"""calc_maps

        Calculates the coupled magnetization and lattice dynamics, see
        :class:`MagnetoElastic`. The magnetization model is prepared by the
        ``setup`` of the ``magnetization`` simulation, see
        :meth:`LLG.setup <udkm1Dsim.simulations.magnetization.LLG.setup>` and
        :meth:`LLB.setup <udkm1Dsim.simulations.magnetization.LLB.setup>`,
        which receives the ``temp_map`` and the ``kwargs``. The strain is not
        an input but a result. The chain starts at rest and the initial
        magnetization defines the zero of the magnetoelastic stress, i.e. the
        structure is in equilibrium with its initial magnetization.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            temp_map (ndarray[float]): spatio-temporal temperature map.
            delta_temp_map (ndarray[float]): spatio-temporal differential
                temperature map.
            **kwargs (optional): inputs of the magnetization model.

        Returns:
            result (dict): ``strain_map`` :math:`M \times L`,
            ``magnetization_map`` :math:`M \times L \times 3`,
            ``sublattice_map`` :math:`M \times L \times P \times 3`,
            ``stress_map`` :math:`M \times L` [Pa] and ``velocities``
            :math:`M \times L` [m/s].

        """
        t1 = time()
        if kwargs.get('strain_map', None) is not None:
            raise ValueError('The strain is a result of the coupled simulation and must not be '
                             'given as strain_map!')
        kwargs.pop('strain_map', None)
        delays = Magnetization.parse_delays(delays)
        M = len(delays)
        L = self.S.get_number_of_layers()
        mag = self.magnetization
        phonon = self.phonon

        # magnetization model
        setup = mag.setup(delays, temp_map=temp_map, **kwargs)
        params = setup.params
        mag_idx = np.flatnonzero(setup.is_magnetic)

        # lattice
        temp_map, delta_temp_map = phonon.check_temp_maps(temp_map, delta_temp_map, delays)
        self.disp_message('Calculating linear thermal expansion ...')
        sticks, _ = phonon.calc_sticks_from_temp_map(temp_map, delta_temp_map)
        thicknesses = self.S.get_layer_property_vector('_thickness')
        masses = self.S.get_layer_property_vector('_mass_unit_area')
        spring_consts = np.reshape(self.S.get_layer_property_vector('spring_const'), (L, -1))
        damping = self.S.get_layer_property_vector('_phonon_damping')
        viscosities = self.S.get_layer_property_vector('_phonon_viscosity')
        viscous_consts = None
        if np.any(viscosities != 0):
            viscous_consts = phonon_kernel.viscous_constants(viscosities, thicknesses)
        # elastic constants C = rho v^2 = k d / A of the harmonic springs
        elastic_consts = spring_consts[:, 0]*thicknesses/phonon_kernel.UNIT_AREA
        if np.any(elastic_consts[mag_idx] <= 0):
            raise ValueError('All magnetic layers need a sound velocity for the magnetoelastic '
                             'coupling!')

        # reference of the magnetoelastic stress: the initial state
        m0, ref0 = kernel.magnetization_and_reference(
            delays[0], np.asarray(setup.init_state, dtype=float).ravel(), mag.model,
            setup.inputs, params)
        stress0 = mag_kernel.magnetoelastic_stress(m0, ref0, params)

        system = kernel.CoupledSystem(
            model=mag.model, inputs=setup.inputs, params=params, mag_idx=mag_idx, L=L,
            delays=delays,
            heat_forces=None if phonon.only_heat
            else phonon_kernel.force_from_heat(sticks, spring_consts),
            heat_strains=sticks/thicknesses[np.newaxis, :],
            damping=damping, spring_consts=spring_consts, viscous_consts=viscous_consts,
            masses=masses, thicknesses=thicknesses, elastic_consts=elastic_consts,
            stress0=stress0, back_action=bool(self.back_action))

        backend_options = dict(self.backend_options)
        if setup.backend_options.get('method', 'rk45') == 'rk4' \
                and backend_options.get('method', 'rk45') != 'rk4':
            # the magnetization model requires a fixed step, e.g. the LLB with
            # exchange relaxation
            backend_options = dict(setup.backend_options)

        self.disp_message('Calculating coupled magnetoelastic dynamics ...')
        strain_map, velocities, mag_map, stress = kernel.solve(
            setup.init_state, system, phonon.only_heat, self.ode_options, backend_options,
            self.progress_bar)

        if isinstance(mag, LLB):
            mag.check_demagnetization_collapse(mag_map, setup.temps, params)
        magnetization_map, sublattice_map = mag.embed_magnetization(
            mag_map, setup.is_magnetic, L, params)
        stress_map = np.zeros((M, L))
        stress_map[:, mag_idx] = stress

        self.disp_message(f'Elapsed time for _magnetoelastic_maps_: {time()-t1:f} s')
        return {'strain_map': strain_map, 'magnetization_map': magnetization_map,
                'sublattice_map': sublattice_map, 'stress_map': stress_map,
                'velocities': velocities}
