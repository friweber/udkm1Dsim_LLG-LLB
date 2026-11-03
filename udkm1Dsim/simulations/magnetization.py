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

__all__ = ['Magnetization', 'LLG', 'iLLG', 'LLB']

__docformat__ = 'restructuredtext'

import warnings
from os import path
from time import time
from types import SimpleNamespace

import numpy as np

from ..helpers import (
    convert_cartesian_to_polar,
    convert_polar_to_cartesian,
    finderb,
    make_hash_md5,
)
from ..structures.atoms import AtomMixed
from ..structures.layers import UnitCell
from .kernels import HAS_NUMBA
from .kernels import magnetization_scipy as reference_kernel
from .kernels.magnetization_scipy import MagneticParameters
from .kernels.mean_field import (
    TABLE,
    equilibrium_tables,
    interpolate_tables_map,
    temperature_grid,
)
from .simulation import Simulation


class Magnetization(Simulation):
    r"""Magnetization

    Base class for all magnetization simulations.

    Every magnetic layer carries :math:`P \geq 1` magnetic sublattices, see
    :attr:`~udkm1Dsim.structures.layers.Layer.num_sublattices`, which are
    coupled by the mean-field exchange matrix
    :attr:`~udkm1Dsim.structures.layers.Layer.mf_exch_coupling` of the layer.
    A single sublattice is a ferromagnet, two antiferromagnetically coupled
    sublattices form a ferrimagnet or, for identical sublattices, an
    antiferromagnet. This class prepares the inputs and the material
    parameters, caches the results and converts them to polar coordinates.
    The physics - the right-hand sides and the time integration - lives in
    the kernel of the selected ``backend``, either
    :mod:`~udkm1Dsim.simulations.kernels.magnetization_scipy` or
    :mod:`~udkm1Dsim.simulations.kernels.magnetization_numba`, and the
    equilibrium quantities of the mean-field model in
    :mod:`~udkm1Dsim.simulations.kernels.mean_field`.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics, either
            ``scipy`` or ``numba``.

    Attributes:
        S (Structure): sample structure to calculate simulations on.
        force_recalc (boolean): force recalculation of results.
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics, either
            ``scipy`` or ``numba``. The ``numba`` backend requires the
            optional ``numba`` package and falls back to ``scipy`` if it is
            not installed. Both backends yield the same results, hence the
            backend is not part of the hash of the simulation.
        backends (list[str]): description of available backends.
        ode_options (dict): options for scipy solve_ivp ode solver, used by
            the adaptive integrator of the ``scipy`` backend. The ``numba``
            backend uses ``rtol``, ``atol``, ``max_step`` and ``first_step``
            of it.
        backend_options (dict): options of the kernels - ``method`` (``rk45``
            adaptive, default, or ``rk4`` fixed step) and ``max_step``, the
            largest time step of ``rk4`` in seconds.
        temp_sub_system (int): index of the sub-system of the ``temp_map``
            whose temperature drives the mean-field magnetization.

    """

    # model solved by the kernels - set by the sub-classes
    model = None

    def __init__(self, S, force_recalc, **kwargs):
        super().__init__(S, force_recalc, **kwargs)
        self.backends = ['scipy', 'numba']
        self.backend = kwargs.get('backend', 'scipy')
        self.ode_options = {
            'method': 'RK45',
            'first_step': None,
            'max_step': np.inf,
            'rtol': 1e-3,
            'atol': 1e-6,
            }
        self.backend_options = {
            'method': 'rk45',
            'max_step': None,
            }
        self.temp_sub_system = 0

    def __str__(self, output=[]):
        """String representation of this class"""

        output = [['backend', self.backend],
                  ['temperature sub-system', self.temp_sub_system],
                  ] + output
        class_str = 'Magnetization simulation properties:\n\n'
        class_str += super().__str__(output)
        return class_str

    def get_hash(self, **kwargs):
        """get_hash

        Calculates an unique hash given by the delays as well as the sample
        structure hash for relevant magnetic parameters and the model.
        Optionally, part of the ``strain_map``, ``temp_map`` and
        ``mag_norm_map`` are used.

        Args:
            **kwargs (ndarray[float], optional): optional delays, strain,
                temperature and magnetization norm profile as well as
                external magnetic field, initial magnetization and further
                options of the model.

        Returns:
            hash (str): unique hash.

        """
        param = [type(self).__name__, self.model] + self._hash_params()

        for name in ('strain_map', 'temp_map', 'mag_norm_map'):
            if name in kwargs:
                value = kwargs.pop(name)
                if value is not None and np.size(value) > 1e6:
                    value = np.asarray(value).flatten()[0:1000000]
                param.append(value)

        for value in kwargs.values():
            param.append(value)

        return self.S.get_hash(types='magnetic') + '_' + make_hash_md5(param)

    def _hash_params(self):
        """_hash_params

        Simulation settings, apart from the backend, that change the result
        and therefore enter the hash.

        Returns:
            params (list): list of hashable settings.

        """
        return [self.temp_sub_system]

    def num_sublattices(self):
        """num_sublattices

        Largest number of magnetic sublattices of any layer in the structure,
        which is the sublattice dimension of all maps. Layers with fewer
        sublattices are padded.

        Returns:
            P (int): number of sublattices.

        """
        return max(layer.check_sublattices() for layer in self.S.get_unique_layers()[1])

    def check_initial_magnetization(self, init_mag, distances=[]):
        r"""check_initial_magnetization

        Check if a given initial magnetization profile is valid and return it
        for all sublattices of all layers as polar array
        :math:`N \times P \times 3` with the components
        ``[amplitude, phi, gamma]``.

        The profile can be a single vector, valid for all layers and
        sublattices, an :math:`N \times 3` array with one vector per layer, a
        :math:`P \times 3` array with one vector per sublattice or the full
        :math:`N \times P \times 3` array. Whenever a vector is given per
        layer, the sublattices follow the sign pattern of the mean-field
        ground state, i.e. antiferromagnetically coupled sublattices start
        antiparallel. If no initial magnetization is given, the profile is
        determined from the layers: for an
        :class:`~udkm1Dsim.structures.layers.AmorphousLayer` whose atom is an
        :class:`~udkm1Dsim.structures.atoms.AtomMixed` with one constituent per
        sublattice, the magnetization of each constituent initializes its
        sublattice, otherwise the magnetization of the layer is used with the
        sign pattern. In addition, a spatial grid can be provided.

        Args:
            init_mag (ndarray[float]): initial global or local magnetization
                profile.
            distances (ndarray[float, Quantity], optional): spatial grid of the
                initial magnetization.

        Returns:
            init_mag (ndarray[float]): checked initial magnetization as polar
            array :math:`N \times P \times 3` on the according spatial grid.

        """
        layers = self.S.get_unique_layers()
        for layer in layers[1]:
            if isinstance(layer, UnitCell):
                raise TypeError('UnitCells are not yet supported in Magnetization '
                                'simulations! See issue #129.')

        try:
            distances = distances.to('m').magnitude
        except AttributeError:
            pass

        N = len(distances)
        if N == 0:
            # no spatial grid is provided
            N = self.S.get_number_of_layers()
            [distances, _, _] = self.S.get_distances_of_layers(False)

        P = self.num_sublattices()
        # use finderb search to find the corresponding indices between the
        # internal and external spatial grids
        [d_start, _, _] = self.S.get_distances_of_layers(False)
        idx = finderb(distances, d_start)
        handles = self.S.get_layer_vectors()[2]

        result = np.zeros([N, P, 3])
        if len(init_mag) == 0:
            self.disp_message('No explicit initial magnetization given '
                              '- use magnetization of layers instead.')
            for j in range(N):
                layer = handles[idx[j]]
                p = layer.num_sublattices
                atom = getattr(layer, 'atom', None)
                if p > 1 and isinstance(atom, AtomMixed) and atom.num_atoms == p:
                    for a in range(p):
                        constituent = atom.atoms[a][0]
                        result[j, a, :] = [constituent.mag_amplitude,
                                           constituent.mag_phi.to('rad').magnitude,
                                           constituent.mag_gamma.to('rad').magnitude]
                else:
                    magnetization = layer._magnetization
                    vector = np.r_[magnetization['amplitude'], magnetization['phi'],
                                   magnetization['gamma']]
                    result[j, :p, :] = self._apply_sign_pattern(vector, layer)
        else:
            init_mag = np.array(init_mag, dtype=float)
            if init_mag.shape == (3,):
                init_mag = np.tile(init_mag, (N, 1))
            if init_mag.shape == (N, 3):
                for j in range(N):
                    layer = handles[idx[j]]
                    p = layer.num_sublattices
                    result[j, :p, :] = self._apply_sign_pattern(init_mag[j], layer)
            elif init_mag.shape == (P, 3):
                result[:] = init_mag[np.newaxis, :, :]
            elif init_mag.shape == (N, P, 3):
                result[:] = init_mag
            else:
                raise ValueError('The initial magnetization array must have 3, Nx3, Px3 or '
                                 'NxPx3 elements, where N is the number of layers in the '
                                 'structure or the length of the spatial grid provided as '
                                 'distances vector and P the number of sublattices!')
        return result

    @staticmethod
    def _apply_sign_pattern(vector, layer):
        """_apply_sign_pattern

        Repeats a polar magnetization vector for all sublattices of a layer,
        reversing it for the sublattices that are antiparallel in the
        mean-field ground state.

        Args:
            vector (ndarray[float]): polar vector ``[amplitude, phi, gamma]``.
            layer (Layer): layer whose sign pattern is applied.

        Returns:
            vectors (ndarray[float]): polar vectors :math:`p \\times 3`.

        """
        signs = layer.sublattice_sign_pattern()
        vectors = np.tile(vector, (len(signs), 1))
        flip = signs < 0
        vectors[flip, 1] = np.pi - vectors[flip, 1]
        vectors[flip, 2] = vectors[flip, 2] + np.pi
        return vectors

    def get_magnetization_map(self, delays, **kwargs):
        r"""get_magnetization_map

        Returns an absolute ``magnetization_map`` for the sample structure with
        the dimension :math:`M \times N \times 3` with :math:`M` being the
        number of delays and :math:`N` the number of layers in the structure or
        the length of the given spatial grid. Each element of the map contains
        the three magnetization components ``[amplitude, phi, gamma]``.
        The angles ``phi`` and ``gamma`` must be returned in radians as pure
        numpy arrays. For layers with several sublattices this is the net
        magnetization, the sum of the sublattice magnetizations weighted by
        their saturation magnetizations and normalized to the total saturation
        magnetization - see :meth:`get_sublattice_magnetization_map` for the
        sublattices.
        The ``magnetization_map`` can depend on the ``temp_map``,
        ``strain_map`` and ``mag_norm_map`` that can be also calculated for
        the sample structure. More over an external magnetic field ``H_ext``
        and initial magnetization profile ``init_mag`` can be provided.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs (ndarray[float], optional): optional strain,
                temperature and magnetization norm profile as well external
                magnetic field in [T] and initial magnetization.

        Returns:
            magnetization_map (ndarray[float]): spatio-temporal absolute
               magnetization profile.

        """
        return self.get_maps(delays, **kwargs)[0]

    def get_sublattice_magnetization_map(self, delays, **kwargs):
        r"""get_sublattice_magnetization_map

        Returns the magnetization of every sublattice of every layer with the
        dimension :math:`M \times N \times P \times 3` in polar coordinates
        ``[amplitude, phi, gamma]``, see :meth:`get_magnetization_map` for the
        arguments. For single-sublattice structures this is the
        ``magnetization_map`` with an additional axis.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs (ndarray[float], optional): optional strain,
                temperature and magnetization norm profile as well external
                magnetic field in [T] and initial magnetization.

        Returns:
            sublattice_map (ndarray[float]): spatio-temporal magnetization
            profile of the sublattices.

        """
        return self.get_maps(delays, **kwargs)[1]

    def get_maps(self, delays, **kwargs):
        """get_maps

        Calculates or loads the net and the sublattice magnetization maps,
        which are cached together, see :meth:`get_magnetization_map`.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs (ndarray[float], optional): optional inputs.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - net magnetization map.
            - *sublattice_map (ndarray[float])* - sublattice magnetization
              map.

        """
        # create a hash of all simulation parameters
        filename = 'magnetization_map_' \
                   + self.get_hash(delays=delays, **kwargs) \
                   + '.npz'
        full_filename = path.abspath(path.join(self.cache_dir, filename))
        # check if we find some corresponding data in the cache dir
        if path.exists(full_filename) and not self.force_recalc:
            # found something so load it
            tmp = np.load(full_filename)
            if 'sublattice_map' in tmp.files:
                self.disp_message('_magnetization_map_ loaded from file:\n\t' + filename)
                return tmp['magnetization_map'], tmp['sublattice_map']

        t1 = time()
        self.disp_message('Calculating _magnetization_map_ ...')
        # parse the input arguments
        for name in ('strain_map', 'temp_map', 'mag_norm_map'):
            if kwargs.get(name, None) is not None \
                    and not isinstance(kwargs[name], np.ndarray):
                raise TypeError(f'{name:s} must be a numpy ndarray!')
        if ('H_ext' in kwargs):
            if not isinstance(kwargs['H_ext'], np.ndarray):
                raise TypeError('H_ext must be a numpy ndarray!')
            elif kwargs['H_ext'].shape != (3,) and \
                    kwargs['H_ext'].shape != (np.size(delays), 3):
                raise ValueError('H_ext must be a vector with 3 components '
                                 '(H_x, H_y, H_z) or an array of Mx3 with M being '
                                 'the number of delays!')
        if ('init_mag' in kwargs) and len(kwargs['init_mag']) > 0:
            if not isinstance(kwargs['init_mag'], np.ndarray):
                raise TypeError('init_mag must be a numpy ndarray with '
                                'all in radians without units!')
            L = self.S.get_number_of_layers()
            P = self.num_sublattices()
            if kwargs['init_mag'].shape not in [(3,), (L, 3), (P, 3), (L, P, 3)]:
                raise ValueError('init_mag must be a vector with 3 components or an array of '
                                 'Nx3, Px3 or NxPx3 with N being the number of layers and P '
                                 'the number of sublattices.')

        magnetization_map, sublattice_map = self.calc_magnetization_map(delays, **kwargs)

        self.disp_message('Elapsed time for _magnetization_map_:'
                          f' {time()-t1:f} s')
        self.save(full_filename, {'magnetization_map': magnetization_map,
                                  'sublattice_map': sublattice_map},
                  '_magnetization_map_')
        return magnetization_map, sublattice_map

    def calc_magnetization_map(self, delays, **kwargs):
        """calc_magnetization_map

        Calculates the net and the sublattice ``magnetization_map`` - see
        :meth:`get_magnetization_map` for details.

        This method is just an interface and should be overwritten for the
        actual simulations.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs (ndarray[float], optional): optional strain and
                temperature profile as well external magnetic field and initial
                magnetization.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - net magnetization map.
            - *sublattice_map (ndarray[float])* - sublattice magnetization
              map.

        """
        raise NotImplementedError

    def get_mean_field_mag_map(self, temp_map):
        r"""get_mean_field_mag_map

        Returns the mean-field magnetization map see
        :meth:`calc_mean_field_mag_map` for details. The dimension of the map
        are :math:`M \times N` with :math:`M` being the number of delays and
        :math:`N` the number of layers in the structure, plus a trailing
        sublattice axis for structures with several sublattices.

        Args:
            temp_map (ndarray[float]): spatio-temporal electron temperature map.

        Returns:
            mf_mag_map (ndarray[float]): spatio-temporal mean_field
            magnetization map.

        """
        # create a hash of all simulation parameters
        filename = 'mf_magnetization_map_' \
                   + self.get_hash(temp_map=temp_map) \
                   + '.npz'
        full_filename = path.abspath(path.join(self.cache_dir, filename))
        # check if we find some corresponding data in the cache dir
        if path.exists(full_filename) and not self.force_recalc:
            # found something so load it
            tmp = np.load(full_filename)
            mf_mag_map = tmp['mf_mag_map']
            self.disp_message('_mean_field_magnetization_map_ loaded from file:\n\t' + filename)
        else:
            t1 = time()
            self.disp_message('Calculating _mean_field_magnetization_map_ ...')
            # parse the input arguments
            if not isinstance(temp_map, np.ndarray):
                raise TypeError('temp_map must be a numpy ndarray!')

            mf_mag_map = self.calc_mean_field_mag_map(temp_map)

            self.disp_message('Elapsed time for _mean_field_magnetization_map_:'
                              f' {time()-t1:f} s')
            self.save(full_filename, {'mf_mag_map': mf_mag_map},
                      '_mean_field_magnetization_map_')
        return mf_mag_map

    def calc_mean_field_mag_map(self, temp_map):
        r"""calc_mean_field_mag_map

        Calculate the mean-field magnetization map :math:`m_\mathrm{eq}` of
        every layer, the solution of the self-consistent equations

        .. math::

            m_{\mathrm{eq},a} = B_{S_a}\left(\frac{\sum_b J_{ab}\,
            m_{\mathrm{eq},b}}{k_\mathrm{B} T}\right)

        of its coupled sublattices with the Brillouin functions
        :math:`B_S` of their effective spins - the Langevin function for
        infinite spins - see
        :func:`~udkm1Dsim.simulations.kernels.mean_field.equilibrium_tables`,
        from which the map is interpolated. For structures with several
        sublattices the map gets a trailing sublattice axis holding *signed*
        magnetizations: antiferromagnetically coupled sublattices have
        opposite signs, so that the net magnetization shows the compensation
        temperature. The magnetization is zero for non-magnetic layers and
        above the ordering temperature.

        Args:
            temp_map (ndarray[float]): spatio-temporal electron temperature map
                :math:`M \times L`.

        Returns:
            mf_mag_map (ndarray[float]): spatio-temporal mean_field
            magnetization map, :math:`M \times L` for single-sublattice
            structures and :math:`M \times L \times P` otherwise.

        """
        temp_map = np.asarray(temp_map, dtype=float)
        L = self.S.get_number_of_layers()
        params = self.get_magnetic_parameters(np.ones(L, dtype=bool),
                                              temp_max=float(np.max(temp_map)))
        values = interpolate_tables_map(params.temp_grid, params.tables, temp_map)
        mf_mag_map = values[..., TABLE['mag']]*self.sublattice_signs()
        if mf_mag_map.shape[-1] == 1:
            return mf_mag_map[..., 0]
        return mf_mag_map

    def sublattice_signs(self):
        r"""sublattice_signs

        Relative orientation of the sublattices of every layer in the
        mean-field ground state, see
        :meth:`~udkm1Dsim.structures.layers.Layer.sublattice_sign_pattern`,
        padded with ones.

        Returns:
            signs (ndarray[float]): signs :math:`L \times P`.

        """
        handles = self.S.get_layer_vectors()[2]
        signs = np.ones((len(handles), self.num_sublattices()))
        for i, layer in enumerate(handles):
            p = layer.num_sublattices
            signs[i, :p] = layer.sublattice_sign_pattern()
        return signs

    def get_directional_exchange_stiffnesses(self):
        r"""get_directional_exchange_stiffnesses

        Returns the directional exchange stiffnesses with size
        :math:`N \times 2`, with :math:`N` being the number of layers, between
        the :math:`(i-1)^\mathrm{th}` and :math:`i^\mathrm{th}` layers as well
        as between the :math:`i^\mathrm{th}` and :math:`(i+1)^\mathrm{th}`
        layers in the structure.
        In case two neighboring layers are identical the center entry
        of the 3-component `exchange_stiffness` is used. In case of an interface
        to the top :math:`(i-1)\rightarrow i` it will be the first entry and
        for an interface to the bottom :math:`i\rightarrow (i+1)` it will be
        the third entry. The interlayer exchange couples the same sublattice
        of neighbouring layers.

        Returns:
            A (ndarray[float]): directional exchange stiffnesses.

        """
        exch_stiffnesses = self.S.get_layer_property_vector('_exch_stiffness')

        indices, _, _ = self.S.get_layer_vectors()

        A = np.zeros([len(indices), 2])
        interfaces = (np.r_[1, np.diff(indices), 1])
        interfaces[interfaces != 0] = -1
        select = (interfaces+1).astype(np.int16)

        A[:, 0] = exch_stiffnesses[np.arange(len(select[0:-1])), select[0:-1]]

        interfaces[interfaces != 0] = 1
        select = (interfaces+1).astype(np.int16)
        A[:, 1] = exch_stiffnesses[np.arange(len(select[1:])), select[1:]]

        return A

    def get_magnetic_parameters(self, is_magnetic, temp_max=None, exchange_relaxation=False):
        r"""get_magnetic_parameters

        Collects the per-layer and per-sublattice parameters of the magnetic
        layers as the kernels need them, see
        :class:`~udkm1Dsim.simulations.kernels.magnetization_scipy.MagneticParameters`,
        including the temperature tables of the equilibrium quantities of
        every layer, see
        :func:`~udkm1Dsim.simulations.kernels.mean_field.equilibrium_tables`.
        Layers with fewer sublattices than the structure maximum are padded
        with inactive sublattices (``active = 0``) that carry neutral
        parameters. The exchange coupling between two magnetic layers that are
        not direct neighbours in the structure, i.e. separated by a
        non-magnetic spacer, is set to zero.

        Args:
            is_magnetic (ndarray[boolean]): mask of the magnetic layers.
            temp_max (float, optional): largest temperature of the simulation
                [K], which sets the range of the tables. Defaults to None.
            exchange_relaxation (boolean, optional): whether the
                exchange-relaxation rates of the layers are active. Defaults
                to False, in which case they are zero.

        Returns:
            params (MagneticParameters): parameters of the magnetic layers.

        """
        idx = np.flatnonzero(is_magnetic)
        N = len(idx)
        P = self.num_sublattices()
        handles = self.S.get_layer_vectors()[2]

        exch_stiffnesses = self.get_directional_exchange_stiffnesses()[idx, :].copy()
        if N > 1:
            adjacent = np.diff(idx) == 1
            exch_stiffnesses[1:, 0] *= adjacent
            exch_stiffnesses[:-1, 1] *= adjacent
        if N > 0:
            exch_stiffnesses[0, 0] = 0
            exch_stiffnesses[-1, 1] = 0

        def per_layer(name):
            return np.array([float(getattr(handles[i], name)) for i in idx], dtype=float)

        def per_sublattice(name, pad, extra=()):
            values = np.full((N, P) + extra, pad, dtype=float)
            for k, i in enumerate(idx):
                layer = handles[i]
                data = np.asarray(getattr(layer, name), dtype=float)
                p = layer.num_sublattices
                if data.shape[0] == 1 and p > 1:
                    data = np.broadcast_to(data, (p,) + data.shape[1:])
                values[k, :data.shape[0]] = data
            return values

        active = np.zeros((N, P))
        mf_exch_couplings = np.zeros((N, P, P))
        for k, i in enumerate(idx):
            p = handles[i].num_sublattices
            active[k, :p] = 1.0
            mf_exch_couplings[k, :p, :p] = handles[i]._mf_exch_coupling

        curie_temps = per_layer('_curie_temp')
        eff_spins = per_sublattice('_eff_spin', 1.0)
        lambdas = per_sublattice('_lamda', 0.0)
        mag_moments = per_sublattice('_mag_moment', 1.0)
        # padded sublattices must not divide by zero
        eff_spins = np.where(active > 0, eff_spins, 1.0)
        mag_moments = np.where(active > 0, mag_moments, 1.0)
        mag_saturations = np.where(active > 0, per_sublattice('_mag_saturation', 1.0), 1.0)

        # equilibrium tables of the unique layers on a grid that is refined
        # around the ordering temperatures
        temp_max = 0.0 if temp_max is None else float(temp_max)
        T_max = max(1.2*temp_max, 2*float(np.max(curie_temps, initial=0.0)), 1000.0)
        temp_grid = temperature_grid(T_max, curie_temps)
        tables = np.zeros((N, P, 4, len(temp_grid)))
        cache = {}
        for k, i in enumerate(idx):
            key = id(handles[i])
            if key not in cache:
                cache[key] = equilibrium_tables(temp_grid, mf_exch_couplings[k], eff_spins[k],
                                                mag_moments[k], lambdas[k], active[k])
            tables[k] = cache[key]

        return MagneticParameters(
            curie_temps=curie_temps,
            eff_spins=eff_spins,
            lambdas=lambdas,
            mf_exch_couplings=mf_exch_couplings,
            mag_moments=mag_moments,
            aniso_exponents=per_sublattice('_aniso_exponent', 2.0),
            anisotropies=per_sublattice('_anisotropy', 0.0, (3,)),
            mag_saturations=mag_saturations,
            exch_stiffnesses=exch_stiffnesses,
            thicknesses=per_layer('_thickness'),
            gilbert_dampings=per_sublattice('_gilbert_damping', 0.0),
            inertial_times=per_sublattice('_inertial_time', 0.0),
            magnetoelastic_couplings=per_sublattice('_magnetoelastic_coupling', 0.0, (3,)),
            exch_relax_rates=per_layer('_exch_relax_rate')*float(bool(exchange_relaxation)),
            concentrations=per_sublattice('_concentration', 1.0),
            temp_grid=temp_grid,
            tables=tables,
            active=active)

    def solve(self, model, init_state, inputs, params, backend_options=None):
        """solve

        Dispatches the time integration of the model to the kernel of the
        selected backend.

        Args:
            model (str): model to solve, see
                :data:`~udkm1Dsim.simulations.kernels.magnetization_scipy.RHS`.
            init_state (ndarray[float]): initial state of the magnetic layers.
            inputs (Inputs): time-dependent inputs of the magnetic layers.
            params (MagneticParameters): parameters of the magnetic layers.
            backend_options (dict, optional): options of the kernel, defaults
                to the ``backend_options`` of the simulation.

        Returns:
            magnetization_map (ndarray[float]): cartesian spatio-temporal
            magnetization map of the magnetic layers and their sublattices.

        """
        if self.backend == 'numba':
            from .kernels import magnetization_numba as kernel
        else:
            kernel = reference_kernel
        if backend_options is None:
            backend_options = self.backend_options

        return kernel.solve(model, init_state, inputs, params, self.ode_options,
                            backend_options, self.progress_bar)

    def check_map(self, name, values, M, L, sub_system=None):
        r"""check_map

        Checks a spatio-temporal input map and returns it as
        :math:`M \times L` array. Maps with a sub-system dimension
        :math:`M \times L \times K` are reduced to the given ``sub_system``.

        Args:
            name (str): name of the map for error messages.
            values (ndarray[float]): input map.
            M (int): number of delays.
            L (int): number of layers.
            sub_system (int, optional): sub-system to select from a
                three-dimensional map. Defaults to None, in which case a
                three-dimensional map must have a single sub-system.

        Returns:
            values (ndarray[float]): checked map :math:`M \times L`.

        """
        values = np.asarray(values, dtype=float)
        if values.ndim == 3:
            if sub_system is None:
                if values.shape[2] != 1:
                    raise ValueError(f'{name:s} must not contain more than one sub-system!')
                sub_system = 0
            if sub_system >= values.shape[2]:
                raise ValueError(f'Sub-system {sub_system:d} is not contained in {name:s}!')
            values = values[:, :, sub_system]
        if values.shape != (M, L):
            raise ValueError(f'{name:s} must have the dimension M x L (x K), where M is the '
                             'number of delays and L the number of layers!')
        return values

    def check_sublattice_map(self, name, values, M, L):
        r"""check_sublattice_map

        Checks a spatio-temporal input map with an optional sublattice axis
        and returns it as :math:`M \times L \times P` array. A map without
        sublattice axis is broadcast to all sublattices.

        Args:
            name (str): name of the map for error messages.
            values (ndarray[float]): input map :math:`M \times L`,
                :math:`M \times L \times 1` or :math:`M \times L \times P`.
            M (int): number of delays.
            L (int): number of layers.

        Returns:
            values (ndarray[float]): checked map :math:`M \times L \times P`.

        """
        P = self.num_sublattices()
        values = np.asarray(values, dtype=float)
        if values.shape == (M, L) or values.shape == (M, L, 1):
            return np.ascontiguousarray(np.broadcast_to(values.reshape(M, L, 1), (M, L, P)))
        if values.shape != (M, L, P):
            raise ValueError(f'{name:s} must have the dimension M x L or M x L x P, where M is '
                             'the number of delays, L the number of layers and P the number of '
                             'sublattices!')
        return values

    def embed_magnetization(self, mag_map, is_magnetic, L, params):
        r"""embed_magnetization

        Embeds the cartesian result of the kernels for the magnetic layers into
        the maps of all layers and converts them to polar coordinates. The net
        magnetization of a layer is the sum of its sublattice magnetizations
        weighted by their saturation magnetizations and normalized to the total
        saturation magnetization, so that it equals the sublattice
        magnetization for a single sublattice.

        Args:
            mag_map (ndarray[float]): cartesian magnetization map
                :math:`M \times N \times P \times 3` of the magnetic layers.
            is_magnetic (ndarray[boolean]): mask of the magnetic layers.
            L (int): number of layers.
            params (MagneticParameters): parameters of the magnetic layers.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - polar net magnetization
              map :math:`M \times L \times 3`.
            - *sublattice_map (ndarray[float])* - polar sublattice
              magnetization map :math:`M \times L \times P \times 3`.

        """
        M, N, P = mag_map.shape[0:3]
        sublattice_map = np.zeros([M, L, P, 3])
        sublattice_map[:, is_magnetic, :, :] = mag_map

        weights = params.mag_saturations*params.active
        total = np.sum(weights, axis=1)
        total[total == 0] = 1.0
        net = np.einsum('mnpc,np->mnc', mag_map, weights)/total[np.newaxis, :, np.newaxis]
        magnetization_map = np.zeros([M, L, 3])
        magnetization_map[:, is_magnetic, :] = net

        return convert_cartesian_to_polar(magnetization_map), \
            convert_cartesian_to_polar(sublattice_map)

    @staticmethod
    def parse_delays(delays):
        """parse_delays

        Delays as plain float array in seconds.

        Args:
            delays (ndarray[Quantity, float]): delays.

        Returns:
            delays (ndarray[float]): delays [s].

        """
        try:
            delays = delays.to('s').magnitude
        except AttributeError:
            pass
        return np.asarray(delays, dtype=float)

    @property
    def backend(self):
        return self._backend

    @backend.setter
    def backend(self, backend):
        if backend not in self.backends:
            raise ValueError('backend must be either \'scipy\' or \'numba\'!')
        if backend == 'numba' and not HAS_NUMBA:
            warnings.warn('numba is not installed - falling back to the scipy backend!')
            backend = 'scipy'
        self._backend = backend


class LLG(Magnetization):
    r"""LLG

    Landau-Lifshitz-Gilbert simulations with a prescribed magnetization norm.

    The LLG describes the precession and the transverse relaxation of the
    unit vector :math:`\mathbf{n}_a` of the magnetization of each sublattice
    :math:`a` of each layer

    .. math::

        \frac{d\mathbf{n}_a}{dt} = \frac{\gamma_e}{1+\alpha_a^2}\left(
            \mathbf{n}_a \times \mathbf{B}_a
            + \alpha_a\, \mathbf{n}_a \times (\mathbf{n}_a \times
            \mathbf{B}_a)\right)

    with the Gilbert damping :math:`\alpha_a` (``gilbert_damping`` of the
    layers) and :math:`\gamma_e = -1.761\times10^{11}\,\mathrm{rad\,s^{-1}\,
    T^{-1}}` the gyromagnetic ratio of an electron, see
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.llg_rhs`. The
    norm :math:`m_a(t)` of the magnetization :math:`\mathbf{m}_a = m_a(t)\,
    \mathbf{n}_a` is not a dynamic variable but an input, which can be

    #. given directly as ``mag_norm_map``, e.g. from a microscopic
       three-temperature model solved with the :class:`~.heat.Heat` class,
       where one sub-system of the ``temp_map`` holds the magnetization, see
       ``norm_sub_system``,
    #. derived from the ``temp_map`` by the mean-field model, see
       :meth:`~Magnetization.calc_mean_field_mag_map`, or
    #. left at the initial amplitude of the layers.

    The field :math:`\mathbf{B}_a` [T] is the sum of the external field, the
    :func:`anisotropy field
    <udkm1Dsim.simulations.kernels.magnetization_scipy.anisotropy_field>`,
    the :func:`interlayer exchange field
    <udkm1Dsim.simulations.kernels.magnetization_scipy.interlayer_exchange_field>`,
    the :func:`magnetoelastic field
    <udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_field>`
    from the ``strain_map`` and the :func:`mean-field exchange field of the
    other sublattices
    <udkm1Dsim.simulations.kernels.magnetization_scipy.sublattice_exchange_field>`
    of the layer, which couples the sublattices of ferri- and antiferromagnets.
    The temperature-dependence of the anisotropy and magnetoelastic fields is
    scaled with the magnetization norm :math:`m_a(t)`.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics, either
            ``scipy`` or ``numba``.

    Attributes:
        S (Structure): sample structure to calculate simulations on.
        force_recalc (boolean): force recalculation of results.
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics.
        norm_sub_system (int): index of the sub-system of the ``temp_map``
            that holds the magnetization norm. Defaults to None, in which
            case the norm is derived from the temperature of the
            ``temp_sub_system`` by the mean-field model.

    """

    model = 'llg'

    def __init__(self, S, force_recalc, **kwargs):
        super().__init__(S, force_recalc, **kwargs)
        self.norm_sub_system = None

    def __str__(self, output=[]):
        """String representation of this class"""
        output = [['norm sub-system', self.norm_sub_system]] + output
        class_str = 'Landau-Lifshitz-Gilbert Magnetization Dynamics simulation ' \
                    'properties:\n\n'
        class_str += super().__str__(output)
        return class_str

    def _hash_params(self):
        return super()._hash_params() + [self.norm_sub_system]

    def calc_magnetization_map(self, delays, mag_norm_map=None, temp_map=None,
                               H_ext=np.array([0, 0, 0]), init_mag=[], strain_map=None,
                               **kwargs):
        r"""calc_magnetization_map

        Calculates the magnetization maps using the Landau-Lifshitz-Gilbert
        equation for a given delay range and magnetization norm.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            mag_norm_map (ndarray[float], optional): spatio-temporal
                magnetization norm map :math:`M \times L` for all sublattices
                or :math:`M \times L \times P` per sublattice.
            temp_map (ndarray[float], optional): spatio-temporal temperature
                map, used for the magnetization norm if no ``mag_norm_map``
                is given.
            H_ext (ndarray[float], optional): external magnetic field
                (H_x, H_y, H_z) [T], either constant or one vector per delay.
            init_mag (ndarray[float], optional): initial magnetization in
                polar coordinates, see
                :meth:`~Magnetization.check_initial_magnetization`. Only its
                directions are used.
            strain_map (ndarray[float], optional): spatio-temporal strain map.
            **kwargs: model-specific options, see :class:`iLLG`.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - net magnetization map.
            - *sublattice_map (ndarray[float])* - sublattice magnetization
              map.

        """
        t1 = time()
        setup = self.setup(delays, mag_norm_map=mag_norm_map, temp_map=temp_map, H_ext=H_ext,
                           init_mag=init_mag, strain_map=strain_map, **kwargs)
        mag_map = self.solve(self.model, setup.init_state, setup.inputs, setup.params,
                             setup.backend_options)

        maps = self.embed_magnetization(mag_map, setup.is_magnetic, setup.L, setup.params)
        self.disp_message(f'Elapsed time for _{type(self).__name__:s}_: {time()-t1:f} s')

        return maps

    def setup(self, delays, mag_norm_map=None, temp_map=None, H_ext=np.array([0, 0, 0]),
              init_mag=[], strain_map=None, **kwargs):
        r"""setup

        Prepares everything the kernels need to solve the model - the initial
        state, the time-dependent inputs and the parameters of the magnetic
        layers - see :meth:`calc_magnetization_map` for the arguments. It is
        shared with the coupled
        :class:`~udkm1Dsim.simulations.magnetoelastic.MagnetoElastic`
        simulations.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            mag_norm_map (ndarray[float], optional): magnetization norm map.
            temp_map (ndarray[float], optional): temperature map.
            H_ext (ndarray[float], optional): external magnetic field [T].
            init_mag (ndarray[float], optional): initial magnetization.
            strain_map (ndarray[float], optional): strain map.
            **kwargs: model-specific options, see :class:`iLLG`.

        Returns:
            setup (SimpleNamespace): ``init_state``, ``inputs``, ``params``,
            ``is_magnetic``, ``L``, ``backend_options`` and the ``temps`` of
            the magnetic layers (None for the LLG).

        """
        delays = self.parse_delays(delays)
        M = len(delays)
        L = self.S.get_number_of_layers()

        init_mag = self.check_initial_magnetization(init_mag)
        # only the directions of the initial magnetization are used
        init_dir = init_mag.copy()
        init_dir[:, :, 0] = 1
        init_dir = convert_polar_to_cartesian(init_dir)

        # the magnetization norm
        if mag_norm_map is not None:
            norm_map = self.check_sublattice_map('mag_norm_map', mag_norm_map, M, L)
        elif temp_map is not None:
            if self.norm_sub_system is not None:
                norms = self.check_map('temp_map', temp_map, M, L, self.norm_sub_system)
            else:
                temps = self.check_map('temp_map', temp_map, M, L, self.temp_sub_system)
                norms = np.abs(self.get_mean_field_mag_map(temps))
            norm_map = self.check_sublattice_map('temp_map', norms, M, L)
        else:
            norm_map = np.tile(np.abs(init_mag[np.newaxis, :, :, 0]), (M, 1, 1))

        if strain_map is not None:
            strain_map = self.check_map('strain_map', strain_map, M, L)

        # magnetic layers carry a saturation magnetization
        handles = self.S.get_layer_vectors()[2]
        is_magnetic = np.array([np.any(np.asarray(layer._mag_saturation) > 0)
                                for layer in handles])
        params = self.get_magnetic_parameters(is_magnetic)
        self.check_parameters(params)
        N, P = params.active.shape

        inputs = reference_kernel.prepare_inputs(
            delays, N, P, H_ext, norm_map=norm_map[:, is_magnetic],
            strain_map=None if strain_map is None else strain_map[:, is_magnetic])
        init_state = self.get_initial_state(init_dir[is_magnetic], inputs, params, is_magnetic,
                                            **kwargs)
        return SimpleNamespace(init_state=init_state, inputs=inputs, params=params,
                               is_magnetic=is_magnetic, L=L,
                               backend_options=self.backend_options, temps=None)

    def check_parameters(self, params):
        """check_parameters

        Checks the parameters of the magnetic layers for the model.

        Args:
            params (MagneticParameters): parameters of the magnetic layers.

        """
        pass

    def get_initial_state(self, init_dir, inputs, params, is_magnetic, **kwargs):
        """get_initial_state

        Returns the initial state of the kernels, which are the unit vectors of
        the sublattices of the magnetic layers for the LLG.

        Args:
            init_dir (ndarray[float]): initial unit vectors of the magnetic
                layers :math:`N \\times P \\times 3`.
            inputs (Inputs): time-dependent inputs of the magnetic layers.
            params (MagneticParameters): parameters of the magnetic layers.
            is_magnetic (ndarray[boolean]): mask of the magnetic layers.
            **kwargs: model-specific options.

        Returns:
            init_state (ndarray[float]): initial state.

        """
        return init_dir


class iLLG(LLG):
    r"""iLLG

    Inertial Landau-Lifshitz-Gilbert simulations with a prescribed
    magnetization norm.

    The inertial LLG of :cite:t:`ciornei2011` adds the inertia of the
    magnetization to the LLG of each sublattice

    .. math::

        \frac{d\mathbf{n}}{dt} = \gamma_e\, \mathbf{n} \times
            \mathbf{B} + \alpha\, \mathbf{n} \times \left(
            \frac{d\mathbf{n}}{dt} + \tau \frac{d^2\mathbf{n}}{dt^2}\right)

    with the inertial relaxation time :math:`\tau` (``inertial_time`` of the
    layers), which gives rise to a nutation of the magnetization at the
    frequency :math:`1/(\alpha\tau)`. The second-order equation is split into
    two first-order equations for the unit vector and its velocity
    :math:`\mathbf{v} = d\mathbf{n}/dt`, see
    :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.illg_rhs`.
    All magnetic sublattices must have a non-zero Gilbert damping and inertial
    relaxation time. Apart from that everything is identical to the
    :class:`LLG`.

    The nutation has to be resolved by the explicit integrators, so the time
    steps are of the order of :math:`\alpha\tau`. For delay ranges of many
    picoseconds the ``numba`` backend is strongly recommended.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics, either
            ``scipy`` or ``numba``.

    Attributes:
        S (Structure): sample structure to calculate simulations on.
        force_recalc (boolean): force recalculation of results.
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics.
        norm_sub_system (int): index of the sub-system of the ``temp_map``
            that holds the magnetization norm.

    """

    model = 'illg'

    def __str__(self, output=[]):
        """String representation of this class"""
        class_str = 'Inertial Landau-Lifshitz-Gilbert Magnetization Dynamics simulation ' \
                    'properties:\n\n'
        class_str += super().__str__(output)
        return class_str

    def calc_magnetization_map(self, delays, mag_norm_map=None, temp_map=None,
                               H_ext=np.array([0, 0, 0]), init_mag=[], strain_map=None,
                               init_velocity=None):
        r"""calc_magnetization_map

        Calculates the magnetization maps using the inertial
        Landau-Lifshitz-Gilbert equation for a given delay range and
        magnetization norm.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            mag_norm_map (ndarray[float], optional): spatio-temporal
                magnetization norm map :math:`M \times L` or
                :math:`M \times L \times P`.
            temp_map (ndarray[float], optional): spatio-temporal temperature
                map, used for the magnetization norm if no ``mag_norm_map``
                is given.
            H_ext (ndarray[float], optional): external magnetic field
                (H_x, H_y, H_z) [T], either constant or one vector per delay.
            init_mag (ndarray[float], optional): initial magnetization in
                polar coordinates. Only its directions are used.
            strain_map (ndarray[float], optional): spatio-temporal strain map.
            init_velocity (ndarray[float], optional): initial velocity
                :math:`d\mathbf{n}/dt` of the unit vectors [1/s], a single
                vector, one per layer :math:`L \times 3`, one per sublattice
                :math:`P \times 3` or :math:`L \times P \times 3`. Defaults to
                None, in which case the velocity of the LLG for the initial
                state is used, which avoids an artificial nutation at the
                start.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - net magnetization map.
            - *sublattice_map (ndarray[float])* - sublattice magnetization
              map.

        """
        return super().calc_magnetization_map(delays, mag_norm_map=mag_norm_map,
                                              temp_map=temp_map, H_ext=H_ext,
                                              init_mag=init_mag, strain_map=strain_map,
                                              init_velocity=init_velocity)

    def check_parameters(self, params):
        """check_parameters

        The inertial LLG requires a non-zero Gilbert damping and inertial
        relaxation time for all magnetic sublattices.

        Args:
            params (MagneticParameters): parameters of the magnetic layers.

        """
        active = params.active > 0
        if np.any(params.gilbert_dampings[active] <= 0) \
                or np.any(params.inertial_times[active] <= 0):
            raise ValueError('The inertial LLG requires a gilbert_damping > 0 and an '
                             'inertial_time > 0 for all magnetic sublattices!')

    def get_initial_state(self, init_dir, inputs, params, is_magnetic, init_velocity=None,
                          **kwargs):
        """get_initial_state

        Returns the initial state of the kernels, which are the unit vectors of
        the sublattices of the magnetic layers and their velocities for the
        inertial LLG.

        Args:
            init_dir (ndarray[float]): initial unit vectors of the magnetic
                layers :math:`N \\times P \\times 3`.
            inputs (Inputs): time-dependent inputs of the magnetic layers.
            params (MagneticParameters): parameters of the magnetic layers.
            is_magnetic (ndarray[boolean]): mask of the magnetic layers.
            init_velocity (ndarray[float], optional): initial velocities.
                Defaults to None.

        Returns:
            init_state (ndarray[float]): initial state :math:`2 \\times N
            \\times P \\times 3`.

        """
        N, P = init_dir.shape[0:2]
        if init_velocity is None:
            # the velocity of the LLG for the initial state
            velocity = reference_kernel.llg_rhs(inputs.delays[0], init_dir.ravel(), inputs,
                                                params).reshape(N, P, 3)
        else:
            init_velocity = np.asarray(init_velocity, dtype=float)
            L = len(is_magnetic)
            if init_velocity.shape == (3,):
                velocity = np.tile(init_velocity, (N, P, 1))
            elif init_velocity.shape == (P, 3):
                velocity = np.tile(init_velocity, (N, 1, 1))
            elif init_velocity.shape == (L, 3):
                velocity = np.tile(init_velocity[is_magnetic, np.newaxis, :], (1, P, 1))
            elif init_velocity.shape == (L, P, 3):
                velocity = init_velocity[is_magnetic]
            else:
                raise ValueError('init_velocity must be a vector with 3 components or an '
                                 'array of Lx3, Px3 or LxPx3 with L being the number of layers '
                                 'and P the number of sublattices!')

        return np.stack((init_dir, velocity))


class LLB(Magnetization):
    r"""LLB

    Mean-field Landau-Lifshitz-Bloch simulations for one or two sublattices.

    Please find a detailed review on the Landau-Lifshitz-Bloch equation by
    :cite:t:`atxitia2017`, its quantum version by :cite:t:`nieves2014`, the
    derivation for ferrimagnets by :cite:t:`atxitia2012` and the
    exchange-relaxation torque by :cite:t:`raposo2022`.

    In collaboration with Theodor Griepe
    (`@Nilodirf <https://github.com/Nilodirf>`_) from the group of
    Unai Atxitia at Instituto de Ciencia de Materiales de Madrid (ICMM-CSIC).

    The LLB for the magnetization :math:`\mathbf{m}_a` of each sublattice
    :math:`a` of each layer reads

    .. math::

        \frac{d\mathbf{m}_a}{dt}=\gamma_e \left(\mathbf{m}_a \times
          \mathbf{B}_a + \frac{\alpha_{\perp}^a}{m_a^2}\mathbf{m}_a
          \times (\mathbf{m}_a \times \mathbf{B}_a) -
          \frac{\alpha_{\parallel}^a}{m_a^2}(\mathbf{m}_a \cdot
          \mathbf{B}_a) \cdot \mathbf{m}_a\right) + \boldsymbol{\tau}_a^\mathrm{NE}

    see :func:`~udkm1Dsim.simulations.kernels.magnetization_scipy.llb_rhs`.
    The terms describe

    #. **precession** at Larmor frequency,
    #. **transversal damping** (conserving the macrospin length),
    #. **longitudinal damping** (changing macrospin length due to incoherent
       atomistic spin excitations within the layer the macrospin is
       defined on), and
    #. the optional **exchange-relaxation torque** between the two
       sublattices of a layer, see below.

    :math:`\alpha_{\parallel}` and :math:`\alpha_{\perp}` are the longitudinal
    and transverse :func:`damping parameters
    <udkm1Dsim.simulations.kernels.mean_field.damping_parameters>` and
    :math:`\gamma_e = -1.761\times10^{11}\,\mathrm{rad\,s^{-1}\,T^{-1}}` is
    the gyromagnetic ratio of an electron.

    The field :math:`\mathbf{B}_a` [T] is the sum of all relevant magnetic
    interactions:

    * the external magnetic field ``H_ext``
    * the :func:`anisotropy field
      <udkm1Dsim.simulations.kernels.magnetization_scipy.anisotropy_field>`
    * the :func:`interlayer exchange field
      <udkm1Dsim.simulations.kernels.magnetization_scipy.interlayer_exchange_field>`
    * the :func:`magnetoelastic field
      <udkm1Dsim.simulations.kernels.magnetization_scipy.magnetoelastic_field>`
      from the ``strain_map``
    * the :func:`transverse exchange field of the other sublattice
      <udkm1Dsim.simulations.kernels.magnetization_scipy.transverse_sublattice_exchange_field>`
    * the :func:`longitudinal field
      <udkm1Dsim.simulations.kernels.magnetization_scipy.longitudinal_field>`,
      which relaxes the norm of every sublattice towards its equilibrium
      with the :func:`longitudinal susceptibility
      <udkm1Dsim.simulations.kernels.mean_field.longitudinal_susceptibility>`
      and carries the longitudinal exchange between the sublattices

    The equilibrium magnetization, the damping parameters and the
    susceptibilities of every layer depend on the temperature of the
    ``temp_sub_system`` only and are tabulated by the mean-field model, see
    :func:`~udkm1Dsim.simulations.kernels.mean_field.equilibrium_tables`.
    The effective spins ``eff_spin`` of the layers select the model: finite
    spins give the quantum LLB with Brillouin functions, e.g. :math:`S = 1/2`
    for Ni, an infinite spin the classical LLB with the Langevin function, as
    used by the atomistic spin models.

    **Exchange relaxation and all-optical switching.** The relaxation terms
    above transfer angular momentum from every sublattice to the bath only
    and relax each sublattice towards the mean field of the *other*
    sublattice's current direction, so they can quench a sublattice of a
    ferrimagnet to zero under a strong pulse but never flip its sign. The
    reversal needs a second channel that transfers angular momentum directly
    between the sublattices (:cite:t:`mentink2012`, :cite:t:`baryakhtar2013`),
    the deterministic :func:`exchange-relaxation torque
    <udkm1Dsim.simulations.kernels.magnetization_scipy.exchange_relaxation_torque>`
    of :cite:t:`raposo2022`, which is switched on with
    ``exchange_relaxation=True`` and whose rate :math:`\lambda_\mathrm{ex}` is
    the :attr:`~udkm1Dsim.structures.layers.Layer.exch_relax_rate` of the
    layers (0.013 for GdFeCo). It requires two sublattices, their
    :attr:`~udkm1Dsim.structures.layers.Layer.concentration` and a
    **fixed-step integrator**: the torque runs through a :math:`1/m`
    singularity when a sublattice is quenched, which a fixed step carries
    through, whereas an adaptive solver resolves it, walks into the exact
    fixed point :math:`\mathbf{m} = 0` and stays there. With
    ``exchange_relaxation=True`` and an adaptive ``method`` in the
    ``backend_options`` the simulation therefore integrates with ``rk4`` and
    a step of 1 fs.

    Args:
        S (Structure): sample to do simulations with.
        force_recalc (boolean): force recalculation of results.

    Keyword Args:
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics, either
            ``scipy`` or ``numba``.

    Attributes:
        S (Structure): sample structure to calculate simulations on.
        force_recalc (boolean): force recalculation of results.
        save_data (boolean): true to save simulation results.
        cache_dir (str): path to cached data.
        disp_messages (boolean): true to display messages from within the
            simulations.
        progress_bar (boolean): enable tqdm progress bar.
        backend (str): backend for the magnetization dynamics.

    """

    model = 'llb'

    def __str__(self, output=[]):
        """String representation of this class"""
        class_str = 'Landau-Lifshitz-Bloch Magnetization Dynamics simulation ' \
                    'properties:\n\n'
        class_str += super().__str__(output)
        return class_str

    def calc_magnetization_map(self, delays, temp_map, H_ext=np.array([0, 0, 0]), init_mag=[],
                               strain_map=None, exchange_relaxation=False):
        r"""calc_magnetization_map

        Calculates the magnetization maps using the mean-field
        Landau-Lifshitz-Bloch equation (LLB) for a given delay range and
        according temperature map.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            temp_map (ndarray[float]): spatio-temporal temperature map.
            H_ext (ndarray[float], optional): external magnetic field
                (H_x, H_y, H_z) [T], either constant or one vector per delay.
            init_mag (ndarray[float], optional): initial magnetization in
                polar coordinates, see
                :meth:`~Magnetization.check_initial_magnetization`. If none is
                given, the layers start in the equilibrium of their initial
                temperature along the magnetization of their atoms.
            strain_map (ndarray[float], optional): spatio-temporal strain map.
            exchange_relaxation (boolean, optional): add the
                exchange-relaxation torque between the sublattices with the
                ``exch_relax_rate`` of the layers, see :class:`LLB`. Defaults
                to False.

        Returns:
            (tuple):
            - *magnetization_map (ndarray[float])* - net magnetization map.
            - *sublattice_map (ndarray[float])* - sublattice magnetization
              map.

        """
        t1 = time()
        setup = self.setup(delays, temp_map, H_ext=H_ext, init_mag=init_mag,
                           strain_map=strain_map, exchange_relaxation=exchange_relaxation)
        mag_map = self.solve(self.model, setup.init_state, setup.inputs, setup.params,
                             setup.backend_options)
        self.check_demagnetization_collapse(mag_map, setup.temps, setup.params)

        maps = self.embed_magnetization(mag_map, setup.is_magnetic, setup.L, setup.params)
        self.disp_message(f'Elapsed time for _LLB_: {time()-t1:f} s')

        return maps

    def setup(self, delays, temp_map, H_ext=np.array([0, 0, 0]), init_mag=[], strain_map=None,
              exchange_relaxation=False):
        r"""setup

        Prepares everything the kernels need to solve the LLB - the initial
        state, the time-dependent inputs and the parameters of the magnetic
        layers - see :meth:`calc_magnetization_map` for the arguments. It is
        shared with the coupled
        :class:`~udkm1Dsim.simulations.magnetoelastic.MagnetoElastic`
        simulations.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            temp_map (ndarray[float]): spatio-temporal temperature map.
            H_ext (ndarray[float], optional): external magnetic field [T].
            init_mag (ndarray[float], optional): initial magnetization.
            strain_map (ndarray[float], optional): strain map.
            exchange_relaxation (boolean, optional): add the
                exchange-relaxation torque. Defaults to False.

        Returns:
            setup (SimpleNamespace): ``init_state``, ``inputs``, ``params``,
            ``is_magnetic``, ``L``, ``backend_options`` and the ``temps``
            :math:`M \times N` of the magnetic layers.

        """
        delays = self.parse_delays(delays)
        M = len(delays)
        L = self.S.get_number_of_layers()
        if self.num_sublattices() > 2:
            raise ValueError('The LLB is defined for at most two sublattices per layer!')

        temps = self.check_map('temp_map', temp_map, M, L, self.temp_sub_system)
        if strain_map is not None:
            strain_map = self.check_map('strain_map', strain_map, M, L)

        implicit_init_mag = len(init_mag) == 0
        init_mag = self.check_initial_magnetization(init_mag)

        # magnetic layers carry an ordering temperature
        handles = self.S.get_layer_vectors()[2]
        is_magnetic = np.array([layer._curie_temp > 0 for layer in handles])
        params = self.get_magnetic_parameters(is_magnetic, temp_max=np.max(temps),
                                              exchange_relaxation=exchange_relaxation)
        N, P = params.active.shape

        if implicit_init_mag:
            # start in the equilibrium of the initial temperature
            mean_mags = interpolate_tables_map(params.temp_grid, params.tables,
                                               temps[:1, is_magnetic])[0, ..., TABLE['mag']]
            init_mag[is_magnetic, :, 0] *= mean_mags
        init_state = convert_polar_to_cartesian(init_mag)[is_magnetic]

        inputs = reference_kernel.prepare_inputs(
            delays, N, P, H_ext, temp_map=temps[:, is_magnetic],
            strain_map=None if strain_map is None else strain_map[:, is_magnetic])

        backend_options = self.backend_options
        if exchange_relaxation and backend_options.get('method', 'rk45') != 'rk4':
            # the torque runs through a 1/m singularity that only a fixed step
            # carries through - the 1 fs step is the one of the reference
            backend_options = {'method': 'rk4', 'max_step': 1e-15}
            self.disp_message('Exchange relaxation requires a fixed time step - integrating '
                              'with rk4 and a step of 1 fs.')

        return SimpleNamespace(init_state=init_state, inputs=inputs, params=params,
                               is_magnetic=is_magnetic, L=L, backend_options=backend_options,
                               temps=temps[:, is_magnetic])

    def check_demagnetization_collapse(self, mag_map, temps, params):
        r"""check_demagnetization_collapse

        Warns if a sublattice ends at :math:`|\mathbf{m}| < 10^{-6}` although
        its layer is below the ordering temperature at the end of the delay
        range. Without an external field :math:`\mathbf{m} = 0` is an exact
        fixed point of the LLB, which is never left again once reached in
        floating point, and a sublattice that was quenched to a tiny value
        regrows only exponentially slowly from it.

        Args:
            mag_map (ndarray[float]): cartesian magnetization map of the
                magnetic layers :math:`M \times N \times P \times 3`.
            temps (ndarray[float]): temperature map of the magnetic layers
                :math:`M \times N` [K].
            params (MagneticParameters): parameters of the magnetic layers.

        Returns:
            collapsed (ndarray[boolean]): mask :math:`N \times P` of the
            collapsed sublattices.

        """
        if len(mag_map) == 0 or mag_map.shape[1] == 0:
            return np.zeros(params.active.shape, dtype=bool)
        norms = np.sqrt(np.sum(mag_map[-1]**2, axis=2))
        cold = temps[-1] < params.curie_temps
        collapsed = (norms < 1e-6) & (params.active > 0) & cold[:, np.newaxis]
        if np.any(collapsed):
            warnings.warn(f'{int(np.count_nonzero(collapsed)):d} sublattice(s) ended at '
                          '|m| < 1e-6 although the final '
                          'temperature is below the ordering temperature. m = 0 is an exact '
                          'fixed point of the LLB without an external field and a quenched '
                          'sublattice regrows only exponentially slowly - consider a small '
                          'external field or a longer delay range.')
        return collapsed
