# Changelog

All notable changes to the **udkm1Dsim** project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Vacuum added by [#204] closing [#202]
- `MagnetoElastic` simulation of the two-way magnetoelastic interaction: the
  magnetization (`LLG`, `iLLG` or `LLB`) and the linear chain of `PhononNum`
  are integrated as one system (`kernels.magnetoelastic_scipy`). The strain of
  the chain enters the magnetoelastic field and the magnetoelastic stress
  of the magnetization drives the chain. Field and stress derive from the same
  energy, so the coupled dynamics conserve the energy without damping and the
  magnetoelastic damping of Suhl (1998) - the radiation of sound and its
  dissipation by the lattice - follows from the simulation instead of an
  enlarged Gilbert damping. With `PhononNum.only_heat` the lattice follows the
  magnetization quasi-statically. `back_action=False` reproduces the one-way
  coupling
- `magnetoelastic_coupling` of the layers accepts a vector `(b_x, b_y, b_z)`
  per sublattice (`P x 3`) of the energy density `eps_zz sum_k b_k m_k^2`,
  e.g. `(-b2, 0, b2)/(2 sqrt(2))` for the shear coupling of a (110) oriented
  cubic film as in Walz et al., APL 127, 052406 (2025). A scalar remains the
  coupling `B_1` to `m_z`
- `kernels.magnetization_scipy.magnetoelastic_stress`, the reaction of the
  magnetoelastic field on the lattice
- new layer property `phonon_viscosity` [Pa s] adding the stress of the strain
  rate to the phonon simulations in both backends
  (`kernels.phonon_scipy.force_from_viscosity`)
- `PolarMOKE` simulation of the polar magneto-optical Kerr rotation and
  ellipticity and of the reflectivity at normal incidence from the depth
  profiles of the magnetization and strain: both circularly polarized
  eigenmodes are propagated through the stack by characteristic matrices
  (Višňovský) with the new layer property `voigt_constant` and the
  `opt_ref_index` and `opt_ref_index_per_strain` of the layers
- `LLG.setup` and `LLB.setup` preparing the initial state, inputs and
  parameters of the kernels, shared by the magnetization and the
  magnetoelastic simulations
- example for XrayKin added by [#204]
- superstrate introduced by [#204] closing [#134]
- enable automatic numerical integration of layer properties if sympy fails ([#198]) replacing [#110] and closing issue [#109] and [#108]

[#185]: https://github.com/dschick/udkm1Dsim/pull/185
[#188]: https://github.com/dschick/udkm1Dsim/pull/188
[#197]: https://github.com/dschick/udkm1Dsim/pull/197
[#198]: https://github.com/dschick/udkm1Dsim/pull/198
[#110]: https://github.com/dschick/udkm1Dsim/pull/110
[#109]: https://github.com/dschick/udkm1Dsim/issue/109
[#108]: https://github.com/dschick/udkm1Dsim/issue/108
[#204]: https://github.com/dschick/udkm1Dsim/pull/204
[#202]: https://github.com/dschick/udkm1Dsim/issue/202
[#134]: https://github.com/dschick/udkm1Dsim/issue/134

### Changed

- substrates can be a single layer
- Vacuum is default superstrate and substrate

### Deprecated

### Removed

### Fixed

- bug in energy spectrum calculation of analytical phonons ([#212]) closing issue [#84]

[#212]: https://github.com/dschick/udkm1Dsim/pull/212
[#84]: https://github.com/dschick/udkm1Dsim/issue/84

### Security

## [2.4.1] 2026-09-10

### Added

- links to the API from the exmaples ([#185])
- benchmark test via codspeed.io ([#188])
- add example gallery view to docs via myst-sphinx-gallery ([#197])
- `simulations.kernels` sub-package holding the backend-specific evaluators of
  the right-hand side and of the temperature-dependent material properties
  ([#205], [#206], [#207])
- `Heat.backend` to select between the `scipy` and the `numba` kernel. The
  `numba` kernel is not implemented yet and `numba` remains an optional
  dependency, which is probed only in `simulations.kernels` ([#205])
- `LLG` and `iLLG` magnetization simulations solving the Landau-Lifshitz-Gilbert
  and the inertial Landau-Lifshitz-Gilbert equation for a prescribed
  magnetization norm, which is given directly as `mag_norm_map`, taken from a
  sub-system of the `temp_map` (`norm_sub_system`, e.g. from a microscopic
  three-temperature model) or derived from the `temp_map` by the mean-field
  model
- `Magnetization.backend` to select between the `scipy` and the `numba` kernel
  of the magnetization dynamics. The `numba` kernel integrates with an adaptive
  Dormand-Prince Runge-Kutta scheme in nopython mode, an optional fixed-step
  `rk4` is available through `Magnetization.backend_options`
- magnetoelastic field from the `strain_map` for all magnetization models via
  the new layer property `magnetoelastic_coupling`
- new layer properties `gilbert_damping`, `inertial_time` and
  `magnetoelastic_coupling`
- `simulations.kernels.mean_field` with a vectorized solver of the mean-field
  equilibrium magnetization
- `Magnetization.temp_sub_system` to select the sub-system of the `temp_map`
  that drives the mean-field magnetization
- the external field `H_ext` of the magnetization simulations can be given per
  delay as `Mx3` array
- magnetic layers can carry several magnetic sublattices: the magnetic layer
  properties accept one value per sublattice and the new `mf_exch_coupling`
  matrix couples them ferro- or antiferromagnetically, so that `LLG`, `iLLG`
  and `LLB` describe ferromagnets, ferrimagnets and antiferromagnets alike.
  The `LLB` implements the multi-sublattice equation of Atxitia et al. (2012)
  with the coupled mean-field equilibrium (`kernels.mean_field`), the
  ordering temperature is derived from the exchange matrix, and the initial
  sublattice directions come from the constituents of an `AtomMixed`
- the `LLB` is the two-sublattice Landau-Lifshitz-Bloch equation in the form
  of Raposo et al., Phys. Rev. B 105, 104432 (2022), quantum-generalized with
  Brillouin functions: a finite `eff_spin` gives the quantum LLB of Nieves et
  al. (2014) with e.g. the Ni equilibrium curve for `S = 1/2`, an infinite
  `eff_spin` the classical LLB with the Langevin function of the atomistic
  spin models. The equilibrium magnetization, damping parameters and
  longitudinal susceptibilities are tabulated in temperature per layer by
  `kernels.mean_field.equilibrium_tables`
- `LLB.get_magnetization_map(..., exchange_relaxation=True)` adds the
  exchange-relaxation torque of Raposo et al. (their Eq. (5)) between the two
  sublattices of a layer with the new per-layer rate `Layer.exch_relax_rate`
  and the per-sublattice `Layer.concentration` (defaulting to the fractions
  of an `AtomMixed`), which reproduces the deterministic all-optical
  switching of GdFeCo. The torque needs a fixed time step, which the `LLB`
  selects automatically
- `Magnetization.get_sublattice_magnetization_map` returning the
  `M x L x P x 3` map of all sublattices; `get_magnetization_map` returns the
  net magnetization weighted by the saturation magnetizations
- fixed-step `rk4` integration for the `scipy` backend of the magnetization
  simulations through `backend_options`, as for the `numba` backend
- `PhononNum.backend` to select between the `scipy` and the new `numba`
  kernel of the coherent phonon dynamics (`kernels.phonon_scipy`,
  `kernels.phonon_numba`). As for the heat and magnetization simulations the
  class only prepares the thermal stresses and material parameters, the
  forces and the time integration live in the kernels; the `numba` kernel
  integrates with an adaptive Dormand-Prince scheme or a fixed-step `rk4`
  through `PhononNum.backend_options`
- the magnetization kernels are organized by physics: one function per field
  term and one right-hand side per model (`llg_rhs`, `illg_rhs`, `llb_rhs`)
  in both backends, with the material parameters and the time-dependent
  inputs passed as named tuples (`MagneticParameters`, `Inputs`)
- magnetization examples: the LLG with the norm from the adiabatic limit of the
  electron, phonon or spin temperature of a three-temperature model and from
  the microscopic three-temperature model, including its equivalence to the
  quantum LLB for S = 1/2; standing spin waves in Bi:YIG with the LLB driven by
  heat and strain; the inertial LLG nutation driven by the phonons of a Fe/Au
  superlattice; and the all-optical switching of GdFeCo with the LLB including
  the exchange relaxation
- `helpers.convert_cartesian_to_polar` clips the argument of the arccos,
  which could exceed one by rounding for vectors along z

[#185]: https://github.com/dschick/udkm1Dsim/pull/185
[#188]: https://github.com/dschick/udkm1Dsim/pull/188
[#197]: https://github.com/dschick/udkm1Dsim/pull/197
[#205]: https://github.com/dschick/udkm1Dsim/issues/205
[#206]: https://github.com/dschick/udkm1Dsim/issues/206
[#207]: https://github.com/dschick/udkm1Dsim/issues/207

### Changed

- publication list with new bibliography style and reverse ordering ([#195])
- restructured documentation ([#199])
- use pyproject.toml instead of setup.py and use hatchling as build backend ([#210])
- replace flake8 with ruff for linting and formatting ([#211])
- `heat_capacity`, `therm_cond`, and `sub_system_coupling` of a `Layer` are
  stored as a single `sympy` expression. Their string representation and their
  function handle are derived from it on the fly. As the expressions are
  canonical, the string representations - and hence the hash of the sample
  structure for heat simulations - change for inputs that are not already in
  canonical form ([#206])
- `Structure.get_layer_property_vector` determines a property once per unique
  layer instead of once per position of that layer in the structure and takes
  an optional `backend` to compile the temperature-dependent properties
  ([#206])
- a material property string that cannot be converted into a `sympy` expression
  now raises a `ValueError` naming the layer and the string, instead of being
  printed and swallowed, which left the layer with fewer sub-systems than
  requested ([#206])
- a property that cannot be compiled for the selected backend raises a
  `ValueError` naming the layer, the property and the backend ([#205])
- `Heat.odefunc` moved to `simulations.kernels.heat_scipy.odefunc`. Whether a
  thermal conductivity has to be evaluated with a scalar temperature or with
  the temperature vector of all sub-systems is now determined once per
  property instead of on every call of the right-hand side ([#205])
- the physics of the `LLB` moved from static methods into
  `simulations.kernels.magnetization_scipy` and
  `simulations.kernels.magnetization_numba`. The temperature, mean-field
  magnetization, strain and external field are interpolated linearly in time
  inside the right-hand side instead of being held constant between delays.
  The mean-field magnetization is calculated from a table in the reduced
  temperature instead of a root search per temperature
- the magnetic hash of a `Layer` now covers the `aniso_exponent`, the atomic
  magnetic moment, the magnetization and the new magnetic properties, and the
  hash of a magnetization simulation includes its model, hence cached results
  are recalculated
- `simulations.kernels.heat_scipy.odefunc` evaluates the material properties
  once per layer for all of its grid points and hands the implicit solvers the
  sparsity pattern of the Jacobian, which lets them build the Jacobian with a
  number of right-hand side evaluations that scales with the number of
  sub-systems instead of with the number of unknowns. On a 70-layer
  two-temperature stack with 120 delays the heat diffusion with the `scipy`
  backend went from 3.4 s to 0.5 s with identical results, the `numba` backend
  takes 0.1 s after its one-time compilation
- `Heat.calc_temp_map` collects the results of the intervals in a list and
  resamples them with a bilinear interpolation instead of a
  `RectBivariateSpline`, `Heat.get_temperature_after_delta_excitation` solves
  the temperature rise once per unique layer with a vectorized Newton
  iteration, and `Heat.calc_energy_map` and `Heat.calc_energy_flux_map` are
  vectorized over delays and positions
- `helpers.finderb` uses `numpy.searchsorted`
- the `numba` heat kernel derives its time step from the time scales of the
  sub-system coupling and of the pump pulse if `max_step` is not set. One
  Crank-Nicolson step per delay was off by two percent in the phonon
  temperature of an electron-phonon coupled metal, whose coupling time is only
  tens of femtoseconds at room temperature. The explicit half of the source
  and coupling terms now uses the heat capacity of the Picard midpoint as
  well, which makes the scheme second order in time; with the automatic step
  the kernel agrees with a converged `scipy` solution to a few 1e-3, the rest
  being the harmonic face conductivity at material interfaces

[#195]: https://github.com/dschick/udkm1Dsim/pull/195
[#199]: https://github.com/dschick/udkm1Dsim/pull/199
[#210]: https://github.com/dschick/udkm1Dsim/pull/210
[#211]: https://github.com/dschick/udkm1Dsim/pull/211

### Removed

- drop MATLAB support for heat diffusion calculations ([#190] and PR[#191])

[#190]: https://github.com/dschick/udkm1Dsim/issues/190
[#191]: https://github.com/dschick/udkm1Dsim/pull/191

### Fixed

- matplotlib.cm deprecation in Matplotlib 3.11 ([#794da43])
- the exchange field of the `LLB` mixed the vector components of neighbouring
  layers and had the wrong sign, pulling neighbours out of alignment
- the bottom isolating boundary of the `scipy` heat diffusion kernel had the
  wrong sign of the flux
- `Magnetization.get_magnetization_map` rejected a valid `Nx3` initial
  magnetization
- magnetic layers separated by a non-magnetic spacer are no longer coupled by
  the exchange field
- the thermal field of the `LLB` above the Curie temperature multiplied the
  whole bracket by the squared magnetization instead of only its second term,
  as given by the documented formula of Atxitia et al.
- `Heat.get_temperature_after_delta_excitation` returned a zero temperature
  change, since the final and the initial temperature were the same array
- the `scipy` heat kernel could step over a short pump pulse and lose almost
  all of its energy when the delay grid before the excitation was coarse,
  since the adaptive solver started the pulse interval where the source is
  still zero - its `max_step` is now limited to a tenth of the pulse width
  during excitations, as in the `numba` kernel
- the implicit solvers of the `scipy` heat kernel failed with a singular
  matrix for samples with a decoupled sub-system, e.g. the dummy electrons of
  an insulator next to a metal, since the step factor of the internal finite
  differences of `solve_ivp` grows without bound for zero Jacobian columns -
  the kernel now provides its own sparse finite-difference Jacobian, which is
  also several times faster
- the `numba` heat kernel linearised the sub-system coupling such that
  coupled sub-systems did not exchange the same energy, which created a few
  percent of the absorbed energy for hot electrons - the coupling is now taken
  at the Crank-Nicolson midpoint, and the default of `n_picard` is 3
- the `numba` heat kernel failed for material properties with functions such
  as `exp()`, e.g. the microscopic three-temperature model, since the
  generated stepper did not know the `numpy` module

[794da43]: https://github.com/dschick/udkm1Dsim/commit/794da43

## [2.4.0] 2026-07-09
### Added

- calculation of energy maps and energy flux maps from heat diffusion ([#183])
- include variable/elliptical polarization in XrayDynMag ([#180])

[#183]: https://github.com/dschick/udkm1Dsim/issues/183
[#180]: https://github.com/dschick/udkm1Dsim/pull/180

## [2.3.0] 2026-03-16
### Added

- installation instruction of new conda package, see [udkm1dsim-feedstock](https://github.com/conda-forge/udkm1dsim-feedstock) for more details
- temperature-dependence of Debye-Waller factor with example ([#61] and PR[#177])
- fitting example in the docs ([#59] and PR[#179])
- s-polarization in multilayer absorption formalism ([#28] and PR[#181])

### Fixed

- errors in building the docs ([33d3a3c])
- formatting of pint quantities in __str__() methods of structure and simulation objects ([#175] and PR[#176])
- math of Debye-Waller factor (PR[#178])
- heat diffusion calculation is broken when progressbar is disabled ([#167] and [8a5e32d])

[33d3a3c]: https://github.com/dschick/udkm1Dsim/commit/33d3a3c
[#175]: https://github.com/dschick/udkm1Dsim/issues/175
[#176]: https://github.com/dschick/udkm1Dsim/pull/176
[#178]: https://github.com/dschick/udkm1Dsim/pull/178
[#61]: https://github.com/dschick/udkm1Dsim/issues/61
[#177]: https://github.com/dschick/udkm1Dsim/pull/177
[#59]: https://github.com/dschick/udkm1Dsim/issues/59
[#179]: https://github.com/dschick/udkm1Dsim/pull/179
[#167]: https://github.com/dschick/udkm1Dsim/issues/167
[8a5e32d]: https://github.com/dschick/udkm1Dsim/commit/8a5e32d
[#181]: https://github.com/dschick/udkm1Dsim/pull/181
[#28]: https://github.com/dschick/udkm1Dsim/issues/28

## [2.2.0] 2026-03-10

### Added

- compatibility for numpy>=2.0.0 and newer python version >= 3.10 and <= 3.14 ([#157] and PR[#174])

[#157]: https://github.com/dschick/udkm1Dsim/issues/157
[#174]: https://github.com/dschick/udkm1Dsim/pull/174

## [2.1.0] 2026-03-09

### Added

- introduce `nox` automatic testing tool for local testing of multiple python and/or package versions in virtual environments (PR[#171])
- add unit to mf_exch_coupling ([dd134ae])
- improve testing coverage to > 80% (PR [#115])

### Changed

- `Layer.check_input()` always returns `float` ([f71eb1c])
- change GitHub CI Matrix to python 3.9--3.12 ([97b17d8])
- change import of `tqdm` to `auto` module to work with scripts and notebooks ([0c8cecc])

### Fixed

- raise `TypeError` in `Magnetization` class for `UnitCell`s in sample ([7e92efb])

[#171]: https://github.com/dschick/udkm1Dsim/pull/171
[dd134ae]: https://github.com/dschick/udkm1Dsim/commit/dd134ae
[#115]: https://github.com/dschick/udkm1Dsim/pull/115
[f71eb1c]: https://github.com/dschick/udkm1Dsim/commit/f71eb1c
[97b17d8]: https://github.com/dschick/udkm1Dsim/commit/97b17d8
[0c8cecc]: https://github.com/dschick/udkm1Dsim/commit/0c8cecc
[7e92efb]: https://github.com/dschick/udkm1Dsim/commit/7e92efb

## [2.0.5] 2026-03-04

### Fixed

- fix wrong strain dependence of `Atom`s in `UnitCell` when calling `add_atom` method ([#172] and PR[#173])

[#172]: https://github.com/dschick/udkm1Dsim/issues/172
[#173]: https://github.com/dschick/udkm1Dsim/pull/173
