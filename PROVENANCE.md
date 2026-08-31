# Vendored udkm1Dsim

This directory is a vendored copy of the upstream toolbox, kept inside this
repository so that one clone gives you the toolbox, the accelerated solvers,
the section scripts and the document together.

    upstream   https://github.com/dschick/udkm1Dsim.git
    commit     aa8bba89a0543dd2b686c852decadd7048970310
    date       2026-07-22 08:41:05 +0200
    subject    update badges in README
    version    2.4.0

The embedded `.git` was removed on vendoring: it held no local commits or
branches beyond upstream, so nothing is lost that a fresh clone would not
restore, and it was 99 MB of history this repository has no use for.

## What has been added on top of upstream

Mostly additive:

    udkm1Dsim/fast/                  Numba kernels (numpy + numba only;
                                     never imports udkm1Dsim)
    udkm1Dsim/fast/tables.py         material lambdas -> interpolation tables
    udkm1Dsim/fast/*_backup.py       the pre-rewrite heat kernel and bridge,
                                     frozen; see below
    udkm1Dsim/simulations/*_numba.py thin subclasses of Heat, PhononNum,
                                     XrayDyn, and the LLG/LLB magnetization
                                     solvers, that call those kernels
    udkm1Dsim/simulations/_progress.py  a progress bar that works in scripts,
                                     in notebooks, and when switched off

### Upstream files that ARE modified

`udkm1Dsim/__init__.py`
:   gains the new exports (`HeatNumba`, `PhononNumba`, `XrayNumba`,
    `LLGNumba`, `LLBNumba`, `fast`).

`udkm1Dsim/structures/layers.py`
:   `Layer.__init__` gains optional magnetic keywords, every one of them
    inert at its default so an existing structure behaves exactly as before:
    `alpha`, `R` (LLG + M3TM); `aniso_type` / `aniso_k1` / `aniso_k2`
    (hexagonal and cubic anisotropy, alongside the untouched per-axis term);
    `mag_elastic_coupling` / `mag_elastic_q` (magnetoelastic coupling to
    eta_zz); `gyro_ratio`; and `sublattices` / `exch_coupling_inter` for
    two-sublattice ferrimagnets and antiferromagnets.

`udkm1Dsim/simulations/magnetization.py`
:   ONE validation relaxed in `Magnetization.get_magnetization_map`:
    `init_mag` was required to have shape exactly `(3,)`, which the numba
    solvers' per-layer / per-sublattice initial states cannot satisfy. It now
    requires only that the last axis be the 3 vector components; each solver
    does its own, more specific, check against the structure it was built for
    (the base class cannot, since it does not know the sublattice count).
    Upstream `LLB` only ever passes `(3,)`, so its behaviour is unchanged.

To re-sync with upstream, clone it fresh and re-apply the additions above,
then re-apply the three modifications listed here.


## The heat solver rewrite

`fast/heat.py` and `fast/bridge.py` were rewritten to remove three kinds of
weight: comparison switches that had leaked into the physics API (`face_mode`,
`cs_scale`, separate backward-Euler / Crank-Nicolson / forward-Euler entry
points), numerical reverse-engineering of the material files, and a duplicate
M3TM kernel. 1489 lines became 362 + 526 + 513 (the last being the new
`tables.py`), and the M3TM lost its special case entirely.

`fast/heat_backup.py` and `fast/bridge_backup.py` are the previous versions,
frozen as a matched pair, so the two solvers can be differenced on the same
Structure and so scripts written against the old API keep running.
`code/shared/heat_solver.py` and `code/shared/udkm_backend.py` are now
one-line aliases onto that archive rather than third and fourth copies of it.

### What changed in the physics, and what it is worth

*Properties are tabulated, not recognised.* The old bridge matched each
lambdified material string against two hard-coded forms and raised on anything
else. `tables.py` samples whatever lambda it is given and measures three
numerical properties to keep the tables small and accurate -- which arguments
it reads, whether it factorises multiplicatively, and whether a linear or
logarithmic axis interpolates it better. None is a pattern match. Every table
is verified against its own lambda and reports the accuracy it achieved; on the
material files here that is 1.3e-6 worst case in 8.7 MB.

*The M3TM is no longer a special case.* It is a K = 3 run whose third
subsystem has zero conductivity and a rate equation for a coupling -- exactly
how the toolbox itself represents it. Against the toolbox's own Radau solve the
generic stepper lands 2.2x closer than the dedicated kernel it replaces
(5.7e-3 against 1.28e-2 in magnetization), because the magnetization is now
solved point-implicitly through df/dm rather than advanced explicitly.

*A bug the old classification caused.* `k_div` selected the Drude conductivity
kappa_0 T_k/T_j per SUBSYSTEM with no material axis, so one Drude material
turned on the ratio for every material's electrons. Gold's conductivity is a
constant 313 W/(m K) and was being evaluated as 313 T_e/T_p -- 2.5x low at
300 K and 7.5x high at 3000 K -- in every stack that also contained Cu or Ni.
Dependence is now detected per property, so the failure mode cannot recur.
Refitting the eight UXRD samples moves the fluences by at most 0.1 mJ/cm^2 and
improves chi^2 by up to 10%; no conclusion in documentation/uxrd_nicuau.tex
changes.

*No magnetic heat capacity.* Koopmans' M3TM has no magnetic energy in its
balance, and adding c_s(m) to the phonon bath was an ad-hoc repair charged to
the wrong subsystem -- in an itinerant ferromagnet the exchange energy is
electronic. The published model is what runs. For spin energetics, declare a
real spin bath in the material file, which conserves energy by construction.

*One face rule, not a setting.* The width-weighted harmonic mean is what the
kernel implements, full stop. It reproduces the toolbox's own Radau result to
0.2% of the temperature excursion on a real stack, so the alternative bought
nothing; upstream's downwind stencil (`simulations/heat.py:1258-1265`) survives
only in the archive, which is what `sec8_experiments/face_conductivity_demo.py`
runs the comparison on.

*Cache keys now include the solver.* `get_hash` is overridden in both Numba
classes. The parent hashes the sample, delays and excitation -- but not `n_pml`,
`pml_strength`, `safety`, `dt` or `n_picard`, all of which change the answer,
and not the integrator either, so a `Heat` (Radau) result and a `HeatNumba`
result hashed identically and whichever ran first was served to whichever asked
second. With `save_data=True` that was a silent wrong answer; the scripts here
all set `save_data=False`, which is why it never surfaced.


## The magnetization solver rewrite

Same three problems as the heat solver, and the same treatment.

`fast/mean_field.py` is new: the equilibrium mean field in one place. It had
been written four times -- a classical Langevin version and an S = 1/2 version
in `code/sec9_spindynamics/mean_field_llb.py`, a third inside
`llb_single_spin_simple.py`, and the reduced-temperature production one -- next
to four copies of Koopmans' rate law and four of the constitutive laws with
*conflicting* constants (T_C = 600 K against 634 K, c_s0 = 10 against 20).

`run_llg` and `run_llb` were the same RK4 written twice, carrying 22- and
27-argument signatures; the earlier `run_llb` docstring admitted it was
"structurally identical to run_llg". They are now one `run_spin`, with the
material arrays travelling as one bundle and a `_workspace` for the RK stage
buffers. The two right-hand sides stay separate on purpose -- their transverse
conventions genuinely differ, and merging them would hide that.

### Brillouin, and a parameter that did nothing

The mean field was hard-wired to `tanh`, i.e. Brillouin at S = 1/2. `eff_spin`
was a documented Layer property that `ni_precession_llg.py` sets and that
**nothing read**. It is now load-bearing: `brillouin(x, S)` is the general
function, returning `tanh` at S = 1/2 (the exact closed form, which is also
what keeps the S = 1/2 tables identical to the ones it replaces) and
approaching the classical Langevin `coth(x) - 1/x` as S grows -- measured to
converge as 1/S. Equilibrium tables are built per distinct S and cached; the
reduced-temperature universality survives, because `m_e = B_S(c_S m_e/t)` still
depends on temperature only through `t = T/T_C`.

### Choosing a demagnetization mechanism

`LLGNumba` conserves `|m|` by construction, so where the magnitude comes from
is now an explicit parameter rather than an assumption:

    ud.LLGNumba(S, True, magnitude='m3tm')   # Koopmans' rate (default)
    ud.LLGNumba(S, True, magnitude='3tm')    # adiabatic to a real spin bath
    ud.LLGNumba(S, True, magnitude=None)     # bare LLG, |m| conserved
    ud.LLBNumba(S, True)                     # longitudinal is intrinsic

`'3tm'` holds `|m|` at `m_e(T_s)` by operator splitting -- RK4 advances the
direction, the magnitude is then reset -- and *requires* a temp_map with a real
spin temperature in column 2, rather than silently falling back to the electron
temperature and answering a different question.

### A gap in the heat solver that this exposed

`add_spin_bath` (`code/sec8_experiments/stack.py`) turns an inert third channel
into a real spin bath: a real `c_s(T)`, zero conductivity, and a real coupling
to the electrons. That makes the genuine 3TM an ordinary K = 3 heat run and
replaces the dropped `get_temp_map_3tm`.

It did not work at first, and the reason was a real limitation of the tabulated
bridge: a 3TM's electron coupling is `G_ep (T_1 - T_0) + G_es (T_2 - T_0)`,
which reads three subsystems and separates multiplicatively in none of them.
The product-of-factors representation could not express a SUM. Properties are
now a **sum of products**, with a second-order ANOVA decomposition used when
the multiplicative route leaves a core of more than two arguments -- exact
whenever there is no genuine three-way interaction, which is precisely the case
for a sum of pairwise couplings, and verified rather than assumed. Without this
the rewritten heat solver could not run any three-temperature model at all.

### Verified

Ferromagnetic and ferrimagnetic LLG and LLB reproduce their pre-rewrite
trajectories exactly (LLG bit-for-bit; LLB to 3e-14, which is njit-fastmath
`tanh` against numpy's, below the `brentq` tolerance the tables are built to).
The 2TM heat path is bit-identical. Antiferromagnets -- equal sublattices with
`exch_coupling_inter < 0`, which nothing in the repository exercised before --
give a Neel temperature matching `J0 + |J0_AB|` exactly, `|m_A| = |m_B|` to
zero, and zero net moment.
