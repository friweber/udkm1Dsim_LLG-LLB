"""Run the Numba solvers directly from a udkm1Dsim Structure.

The toolbox describes a sample as a Structure of layers carrying property
STRINGS, which it lambdifies and hands to a Radau integrator. The kernels here
want flat per-cell arrays and lookup tables. This module is the translation, so
an existing script switches solver by changing one class name:

    h = ud.Heat(S, True)        ->   h = ud.HeatNumba(S, True)
    temp_map, dTm = h.get_temp_map(delays, init_temp)     # unchanged

NOTHING HERE KNOWS WHAT A MATERIAL PROPERTY MEANS. The previous version
recognised properties by matching their form -- a pairwise coupling matrix, or
Koopmans' rate equation with R and Tc fitted out of it -- and raised on
anything else. tables.py instead samples whatever lambda it is given, so any
expression the toolbox can lambdify runs. Two consequences worth stating:

  * THE M3TM IS NOT A SPECIAL CASE ANY MORE. A material declares it by setting
    c_3 = 1/rho, kappa_3 = 0 and a coupling string holding the rate equation;
    that is exactly how the toolbox itself represents it, and with tabulated
    couplings the generic K = 3 stepper reproduces it. The separate kernel,
    the R/Tc fit, the is_mag/R_cell/Tc_cell arrays and the subsystem
    renumbering that went with it are all gone.

  * A SUBSYSTEM NEED NOT BE A TEMPERATURE. The magnetization column is a state
    variable in [0, 1], so grids are chosen per subsystem from the initial
    condition: values that all lie in [0, 1] are a state variable, anything
    else is a temperature. That is a heuristic, but a safe one -- no physical
    temperature in kelvin is below 1 -- and it is checked after the solve
    rather than trusted.

Everything else is taken from the Heat object: its Structure, its excitation,
its boundary conditions and its own absorption profile, so the material files
remain the single source of truth for both routes.
"""

import numpy as np

from . import heat as hs
from . import phonons as ps
from . import tables as tb

# Grid ranges. Temperatures span the range a strongly pumped metal reaches;
# state variables are gridded on the unit interval they live in.
T_RANGE = (250.0, 10000.0)
STATE_RANGE = (0.0, 1.0)


def _in(value, unit):
    """Magnitude of a pint Quantity in `unit`; passes plain numbers through."""
    try:
        return np.asarray(value.to(unit).magnitude, dtype=float)
    except AttributeError:
        return np.asarray(value, dtype=float)


def _bc_type(kind):
    """udkm1Dsim boundary keyword -> kernel flag."""
    if isinstance(kind, str):
        return hs.DIRICHLET if kind.lower().startswith('temp') else hs.INSULATED
    return hs.DIRICHLET if int(kind) == 1 else hs.INSULATED


def _broadcast_init_temp(init_temp, n):
    """Expand a scalar or single-row initial temperature to one row per cell.

    The toolbox documents init_temp as "float, Quantity, or ndarray", and a
    bare scalar arrives as a (1, K) array after atleast_2d. The kernels index
    it as (K, n_cells) and Numba does not bounds-check, so a scalar would be
    read off the end of a one-element array -- silently, with plausible
    results.
    """
    if init_temp.shape[0] == n:
        return init_temp
    if init_temp.shape[0] == 1:
        return np.repeat(init_temp, n, axis=0)
    raise ValueError(
        f'init_temp has {init_temp.shape[0]} rows but the structure has {n} '
        'cells; pass a scalar, one row, or one row per cell')


def subsystem_ranges(init_temp, K):
    """Per-subsystem grid range, inferred from the initial condition.

    A subsystem whose initial values all lie in [0, 1] is a state variable (a
    magnetization), not a temperature. The M3TM convention marks its magnetic
    cells with a 1 and everything else with a 0, so this reads exactly the
    signal the toolbox's own examples use, without needing a flag.
    """
    ranges = {}
    for k in range(K):
        col = init_temp[:, k]
        state = bool(np.all(col >= 0.0) and np.all(col <= 1.0))
        ranges[k] = STATE_RANGE if state else T_RANGE
    return ranges


def _derivative(fn, k, K):
    """d f / d T_k of a toolbox lambda, as another lambda of the same shape.

    Central differences on a relative step. Tabulated exactly like any other
    property, so a pairwise coupling -- whose derivative is the constant -G --
    comes out as a constant and costs nothing.
    """
    vec = tb.needs_vector(fn)

    def dfn(stack):
        T = np.moveaxis(np.asarray(stack, dtype=float), 0, -1)
        if T.ndim == 0:
            raise TypeError('vector convention')
        step = 1e-6 * np.maximum(np.abs(T[..., k]), 1.0)
        Tp, Tm = T.copy(), T.copy()
        Tp[..., k] += step
        Tm[..., k] -= step
        return (tb.evaluate(fn, Tp, vec) - tb.evaluate(fn, Tm, vec)) / (2 * step)

    return dfn


def read_structure(S, K, init_temp, verbose=True):
    """Flatten a Structure into the arrays and tables the kernel takes."""
    idx, _, _ = S.get_layer_vectors()
    mat = np.asarray(idx, dtype=np.int64)
    _, _, d_mid = S.get_distances_of_layers(False)
    thickness = S.get_layer_property_vector('_thickness')
    rho = S.get_layer_property_vector('_density')
    caps = S.get_layer_property_vector('heat_capacity')
    conds = S.get_layer_property_vector('therm_cond')
    cpls = S.get_layer_property_vector('sub_system_coupling')

    first = {}                       # one representative cell per material
    for i, m in enumerate(mat):
        first.setdefault(int(m), i)
    n_mat = len(first)

    ranges = subsystem_ranges(init_temp, K)
    fixed = [np.mean(ranges[k]) if ranges[k] is STATE_RANGE else 300.0
             for k in range(K)]
    bases = [np.array(fixed, dtype=float)]
    for scale in (5.0, 0.5, 2.7):
        b = np.array(fixed, dtype=float)
        for k in range(K):
            lo, hi = ranges[k]
            b[k] = min(max(b[k] * scale, lo * 1.01), hi * 0.99)
        bases.append(b)

    built, pidx = [], np.zeros((4, n_mat, K), dtype=np.int64)
    worst = 0.0
    for m, i in sorted(first.items()):
        for k in range(K):
            cpl_prop = None
            for kind, src in ((hs.CAP, caps[i][k]), (hs.COND, conds[i][k]),
                              (hs.CPL, cpls[i][k])):
                p = tb.build_property(src, K, ranges, fixed, bases,
                                      name=f'material {m}, subsystem {k}')
                if kind == hs.CPL:
                    cpl_prop = p
                pidx[kind, m, k] = len(built)
                built.append(p)
                worst = max(worst, p['err'])
            # the derivative inherits the coupling's separability rather than
            # re-measuring it through finite-difference noise
            dp = tb.build_property(_derivative(cpls[i][k], k, K), K, ranges,
                                   fixed, bases,
                                   name=f'material {m}, d(coupling_{k})/dT_{k}',
                                   sep_hint=cpl_prop.get('sep'))
            pidx[hs.DCPL, m, k] = len(built)
            built.append(dp)
            worst = max(worst, dp['err'])

    props, terms, facs, data = tb.pack(built, ranges)

    # A subsystem that conducts nowhere gets a diagonal system, not a full
    # tridiagonal solve. The magnetization column is the case that matters,
    # but nothing here is specific to it: any zero-conductivity subsystem
    # qualifies, and it is decided by evaluating the table, not by a flag.
    diffuses = np.zeros(K, dtype=np.int64)
    for k in range(K):
        for m in range(n_mat):
            if any(abs(_table_value(built[pidx[hs.COND, m, k]], ranges, b))
                   > 0.0 for b in bases):
                diffuses[k] = 1
                break

    if verbose:
        print(f'tables: {len(built)} properties, {data.nbytes/1e6:.1f} MB, '
              f'worst interpolation error {worst:.1e}')
    if worst > 1e-4:
        raise ValueError(
            f'a material property could not be tabulated to better than '
            f'{worst:.1e} relative; refusing to run rather than carry that '
            'into the dynamics')

    dz, hf, dP, dE = hs.midpoint_grid(d_mid, thickness)
    return dict(mat=mat, d_mid=d_mid, thickness=thickness, rho=rho,
                dz=dz, hf=hf, dP=dP, dE=dE, pidx=pidx, props=props,
                terms=terms, facs=facs, data=data, diffuses=diffuses,
                ranges=ranges,
                n_mat=n_mat, K=K, tab_err=worst, built=built)


def source_amplitude(h, d_mid, thickness, fluence_Jm2, theta_deg, sigma_s,
                     backside=False):
    """Peak volumetric source S(z) [W/m^3] from the toolbox's own profile."""
    dAdz, _, _, _ = h.get_multilayers_absorption_profile(d_mid,
                                                         backside=backside)
    F = fluence_Jm2 * np.sin(np.deg2rad(theta_deg))
    return (dAdz * F / (np.sqrt(2.0 * np.pi) * sigma_s),
            float(np.sum(dAdz * thickness)))


def auto_step(d, sigma, T_ref=300.0, safety=50.0, dt_cap=5e-14):
    """Pick (dt_fine, dt_coarse) from the physics, not from the output grid.

    Two things need resolving and they differ by three orders:

      during the pulse   the Gaussian itself        -> sigma/20
      after it           the fastest bath coupling  -> tau_min/safety

    with tau_k = C_k / |df_k/dT_k| read straight off the tabulated derivative
    at T_ref -- the same quantity the old code got from the G matrix, but now
    available for any coupling, pairwise or not. It is evaluated cold because
    C_e grows with T_e, so tau is shortest at the start.
    """
    K = d['K']
    probe = np.array([T_ref] * K)
    for k in range(K):
        if d['ranges'][k] is STATE_RANGE:
            probe[k] = 1.0
    rho_of_mat = {}
    for cell, m in enumerate(d['mat']):
        rho_of_mat.setdefault(int(m), d['rho'][cell])

    tau_min = np.inf
    for k in range(K):
        if d['ranges'][k] is STATE_RANGE:
            continue                       # a rate equation, not a bath
        for m, rho_m in rho_of_mat.items():
            cap = rho_m * _table_value(
                d['built'][d['pidx'][hs.CAP, m, k]], d['ranges'], probe)
            dg = abs(_table_value(
                d['built'][d['pidx'][hs.DCPL, m, k]], d['ranges'], probe))
            if cap > 0.0 and dg > 0.0:
                tau_min = min(tau_min, cap / dg)
    dt_fine = sigma / 20.0
    dt_coarse = dt_cap if not np.isfinite(tau_min) else min(tau_min / safety,
                                                            dt_cap)
    return dt_fine, max(dt_coarse, dt_fine)


def _table_value(prop, ranges, T):
    """One built property at one temperature vector, outside the kernel.

    The Python twin of tables.prop_value -- used for the handful of setup-time
    questions (does this subsystem conduct? how fast is its coupling?) that
    would otherwise need a compiled call before the kernel is even assembled.
    """
    total = 0.0
    for term in prop['terms']:
        v = term['scale']
        for f in term['factors']:
            if not f['axes']:
                v *= f['tab'][0]
                continue
            grids = [tb._nodes(*ranges[ax], nn, kd)
                     for ax, nn, kd in zip(f['axes'], f['ns'], f['kinds'])]
            v *= tb._interp(f['tab'], grids, f['kinds'],
                            [np.array([float(T[ax])]) for ax in f['axes']])[0]
        total += v
    return float(total)


# --------------------------------------------------------------------------- #
# Marching, with Rannacher startup
# --------------------------------------------------------------------------- #
def _march(state, delays, dt_fine, dt_coarse, t_switch, t_start, args, out,
           n_rannacher=2, on_step=None):
    """Step across the delay grid, recording a snapshot at each point.

    Integration begins at t_start -- a few sigma before the pulse -- so its
    leading edge is captured even when the first requested delay sits inside
    it. Two step sizes are used, fine through the pulse and coarse after, and a
    single exact partial step closes each segment so simulated time lands on
    the requested delay instead of drifting past it.

    RANNACHER STARTUP. Crank-Nicolson does not damp modes with |lambda| dt >> 1,
    and this problem has them (|lambda| dt ~ 100 at the coarse step), so each
    restart takes `n_rannacher` backward-Euler steps -- L-stable, killing those
    modes in one step -- before switching to Crank-Nicolson for the accuracy. A
    restart belongs at t_start and after every CHANGE of step size, not at
    every output delay, which would leave the march first-order overall.

    On the samples in this repository it changes nothing measurable (1e-6 K);
    the stiff modes are not excited in practice. It is kept as cheap insurance
    for cases where they would be, not because it repairs an observed defect.
    """
    T = state[0]
    hs.run_ntm(hs.CN, np.copy(T), 1, dt_fine, t_start, *args)   # JIT warmup

    total = ((t_switch - t_start) / dt_fine
             + max(0.0, delays[-1] - max(t_switch, t_start)) / dt_coarse)
    if total > 5e7:
        raise ValueError(
            f'{total:.3g} steps would be needed for a '
            f'{(delays[-1]-t_start)*1e12:.3g} ps window -- check that `delays` '
            'carries the units you think it does, and that dt is sensible.')

    eps = 1e-21
    t_act = t_start
    dt_prev = None
    for k in range(len(delays)):
        t_tgt = delays[k]
        while t_tgt - t_act > eps:
            fine = t_act < t_switch - eps
            dt = dt_fine if fine else dt_coarse
            seg_end = min(t_tgt, t_switch) if fine else t_tgt
            steps = int((seg_end - t_act) / dt)         # floor: never overshoot
            if steps > 0:
                if dt != dt_prev:                      # restart: damp first
                    n_be = min(n_rannacher, steps)
                    hs.run_ntm(hs.BE, T, n_be, dt, t_act, *args)
                    t_act += n_be * dt
                    steps -= n_be
                    dt_prev = dt
                if steps > 0:
                    hs.run_ntm(hs.CN, T, steps, dt, t_act, *args)
                    t_act += steps * dt
            rem = seg_end - t_act
            if rem > eps:
                # One exact partial step to land on the delay. It stays
                # Crank-Nicolson: rem < dt, so it is LESS stiff than the steps
                # around it, and taking backward Euler at every output delay
                # would drag the whole march down to first order.
                hs.run_ntm(hs.CN, T, 1, rem, t_act, *args)
                t_act = seg_end
        out[k] = T.T.copy()
        if on_step is not None:
            on_step()
    return out


# --------------------------------------------------------------------------- #
# Drop-in replacement for udkm1Dsim's Heat.get_temp_map
# --------------------------------------------------------------------------- #
def get_temp_map(h, delays, init_temp, dt='auto', n_picard=2, verbose=True,
                 on_step=None, n_rannacher=2):
    """Same call, same return shape, different integrator.

    Returns (len(delays), n_layers, K), with each subsystem in the column the
    toolbox would put it in -- including a magnetization column, when the
    sample declares the M3TM through a coupling string.

    `dt` defaults to 'auto', which resolves the pulse finely and the slow tail
    coarsely (see auto_step); pass a float for a fixed step instead.

    PULSE WIDTH 0. The toolbox treats it as instantaneous deposition. A
    fixed-step solver cannot, so the pulse becomes a Gaussian of sigma = 4 dt --
    a few femtoseconds, far below every other time scale here, but not
    literally zero. Reported when it happens.

    `n_rannacher` is not part of the public API and is here only so the
    demonstration scripts can reach it; HeatNumba does not pass it.
    `n_rannacher=0` disables the backward-Euler startup.
    """
    # .magnitude alone is a trap: udkm1Dsim scripts pass delays in ps, and the
    # bare magnitude would put the whole grid 1e12 out -- which shows up as an
    # absurd step count, not as a wrong answer.
    delays = np.atleast_1d(_in(delays, 's'))
    init_temp = np.atleast_2d(np.asarray(init_temp, dtype=float))
    K = init_temp.shape[1]

    exc = h.excitation
    fluence = float(np.sum(_in(exc['fluence'], 'J/m**2')))
    t0 = float(np.atleast_1d(_in(exc['delay_pump'], 's'))[0])
    fwhm = float(np.atleast_1d(_in(exc['pulse_width'], 's'))[0])
    theta_deg = float(np.atleast_1d(_in(exc['theta'], 'deg'))[0])
    backside = bool(exc.get('backside', False))

    idx, _, _ = h.S.get_layer_vectors()
    n = len(np.asarray(idx))
    init_temp = _broadcast_init_temp(init_temp, n)
    d = read_structure(h.S, K, init_temp, verbose=verbose)

    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    if sigma <= 0.0:
        sigma = 4.0 * (dt if not isinstance(dt, str) else 1e-15)
        if verbose:
            print(f'note: pulse_width = 0 replaced by a Gaussian of '
                  f'sigma = {sigma*1e15:.1f} fs (a fixed-step solver cannot '
                  f'deposit instantaneously)')

    S_amp, _ = source_amplitude(h, d['d_mid'], d['thickness'], fluence,
                                theta_deg, sigma, backside=backside)

    bc = getattr(h, 'boundary_conditions', {}) or {}
    BC = (_bc_type(bc.get('top_type', 'isolator')),
          _bc_type(bc.get('bottom_type', 'isolator')),
          float(getattr(bc.get('top_value', 0.0), 'magnitude',
                        bc.get('top_value', 0.0) or 0.0)),
          float(getattr(bc.get('bottom_value', 0.0), 'magnitude',
                        bc.get('bottom_value', 0.0) or 0.0)))

    if isinstance(dt, str):
        dt_fine, dt_coarse = auto_step(d, sigma)
        if verbose:
            print(f'step size: {dt_fine*1e15:.2f} fs through the pulse, '
                  f'{dt_coarse*1e15:.1f} fs after')
    else:
        dt_fine = dt_coarse = float(dt)
    t_start = min(delays[0], t0 - 6.0 * sigma)
    t_switch = t0 + 6.0 * sigma

    T = np.ascontiguousarray(init_temp.T.copy())
    args = (d['dz'], d['hf'], d['dP'], d['dE'], d['rho'], d['mat'],
            d['pidx'], d['props'], d['terms'], d['facs'], d['data'],
            S_amp, t0, sigma,
            *BC, n_picard, d['diffuses'])
    out = np.empty((len(delays), n, K))
    _march((T,), delays, dt_fine, dt_coarse, t_switch, t_start, args, out,
           n_rannacher=n_rannacher, on_step=on_step)

    _check_ranges(out, d['ranges'], verbose)
    return out


def _check_ranges(out, ranges, verbose=True):
    """Did any subsystem leave the grid its tables were built on?

    Outside the grid, interpolation clamps to the edge value, which is a
    reasonable thing to do and a terrible thing to do silently -- the dynamics
    would simply stop responding to that variable. Cheaper to check once at the
    end than to guard every lookup.
    """
    for k, (lo, hi) in ranges.items():
        col = out[:, :, k]
        if col.min() < lo - 1e-9 or col.max() > hi + 1e-9:
            raise ValueError(
                f'subsystem {k} reached [{col.min():.4g}, {col.max():.4g}] but '
                f'its property tables were built on [{lo:g}, {hi:g}]; results '
                'outside that range would be clamped, not extrapolated')


# --------------------------------------------------------------------------- #
# Drop-in replacement for udkm1Dsim's PhononNum.get_strain_map
# --------------------------------------------------------------------------- #
def _phonon_chain(Pnum, n_pml, pml_strength):
    """The mass-spring chain the kernel integrates, absorber included.

    Returns (m, k, thick, damping, sigma, omega_0, n_phys). The PML appends
    n_pml cells of the sample's LAST material -- same mass, spring and
    thickness, no thermal stress and no damping -- so an acoustic pulse leaves
    the chain instead of echoing off the bottom. n_phys is the original length,
    which is where the results get cut back to.
    """
    S = Pnum.S
    masses = S.get_layer_property_vector('_mass_unit_area')
    thicknesses = S.get_layer_property_vector('_thickness')
    spring_consts = S.get_layer_property_vector('spring_const')
    damping = S.get_layer_property_vector('_phonon_damping')

    m, k_all, thick, sigma, omega_0, n_phys = ps.build_pml(
        masses, spring_consts, thicknesses, n_pml, pml_strength)

    if k_all.ndim > 1 and k_all.shape[1] > 1 and np.any(k_all[:, 1:] != 0):
        raise NotImplementedError(
            'anharmonic spring constants (order > 1) are not implemented in '
            'this solver; use the toolbox for that sample')
    k = np.ascontiguousarray(k_all[:, 0] if k_all.ndim > 1 else k_all)

    gamma = np.zeros(len(m))
    gamma[:n_phys] = damping          # the absorber damps by sigma, not gamma
    return m, k, thick, gamma, sigma, omega_0, n_phys


def _thermal_force(Pnum, temp_map, delta_temp_map, delays, n, n_phys):
    """Thermal stress per cell and delay, from the TOOLBOX's own routines.

    calc_sticks_from_temp_map and calc_force_from_heat are the toolbox's, so
    the material files stay the single source of truth and any difference
    between the two solvers is attributable to the integration alone.
    """
    temp_map, delta_temp_map = Pnum.check_temp_maps(temp_map, delta_temp_map,
                                                    delays)
    sticks, _ = Pnum.calc_sticks_from_temp_map(temp_map, delta_temp_map)
    spring_consts = Pnum.S.get_layer_property_vector('spring_const')
    F_heat = type(Pnum).calc_force_from_heat(sticks, spring_consts)   # (L, M)

    F = np.zeros((n, F_heat.shape[1]))
    F[:n_phys] = F_heat               # the absorber carries no thermal stress
    return F


def _march_strain(state, delays, dt, chain, F, out, on_step=None):
    """Integrate the chain across the delay grid, recording strain at each.

    Each delay is reached by whole steps plus ONE exact partial step. Without
    that partial step every sample sits up to dt/2 away from its label, which
    on an oscillation of picosecond period is an O(dt) error -- big enough to
    mask the integrator's own second-order convergence.
    """
    x, v, Phi, Psi = state
    m, k, thick, gamma, sigma, omega_0, n_phys = chain
    use_pml = float(np.max(sigma)) > 0.0
    t_act = delays[0]
    for j in range(len(delays)):
        span = delays[j] - t_act
        steps = int(span / dt)
        if steps > 0:
            ps.run_strain(x, v, Phi, Psi, steps, dt, t_act, k, m, gamma, F,
                          delays, sigma, omega_0, use_pml)
            t_act += steps * dt
        rem = delays[j] - t_act
        if rem > 1e-21:
            ps.run_strain(x, v, Phi, Psi, 1, rem, t_act, k, m, gamma, F,
                          delays, sigma, omega_0, use_pml)
            t_act = delays[j]
        # strain is the shift difference across a cell; the last physical cell
        # has no neighbour inside the sample, matching the toolbox's zero
        out[j, :-1] = (x[1:n_phys] - x[:n_phys - 1]) / thick[:n_phys - 1]
        out[j, -1] = 0.0
        if on_step is not None:
            on_step()
    return out


def get_strain_map(Pnum, delays, temp_map, delta_temp_map, dt=None,
                   n_pml=0, pml_strength=1.0, safety=0.05, verbose=True,
                   on_step=None):
    """Same call, same return shape, different integrator.

        strain_map = Pnum.get_strain_map(delays, temp_map, delta_temp)  # Radau
        strain_map = get_strain_map(Pnum, delays, temp_map, delta_temp) # Verlet

    Returns (len(delays), n_layers), as the toolbox does.

    n_pml > 0 appends that many absorbing cells, letting the substrate be cut
    back to whatever the acoustics no longer needs. It absorbs SOUND ONLY: the
    substrate must still be long enough for the heat to spread into, which is a
    separate check and an easy one to forget.
    """
    delays = np.atleast_1d(_in(delays, 's'))
    chain = _phonon_chain(Pnum, n_pml, pml_strength)
    m, k, thick, gamma, sigma, omega_0, n_phys = chain
    n = len(m)

    F = _thermal_force(Pnum, temp_map, delta_temp_map, delays, n, n_phys)

    if dt is None:
        dt = ps.cfl_step(k, m, safety)
    if verbose:
        print(f'phonon step {dt*1e15:.1f} fs '
              f'({(delays[-1]-delays[0])/dt:.0f} steps'
              + (f', {n_pml} PML cells' if n_pml else '') + ')')

    # Compile the kernel on throwaway state before the timed march, so the
    # first delay does not absorb the JIT cost and report it as physics.
    ps.run_strain(np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n), 1, dt,
                  delays[0], k, m, gamma, F, delays, sigma, omega_0,
                  float(np.max(sigma)) > 0.0)

    state = (np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n))
    out = np.empty((len(delays), n_phys))
    _march_strain(state, delays, dt, chain, F, out, on_step=on_step)

    if not np.all(np.isfinite(out)):
        raise FloatingPointError(
            f'the strain integration diverged at dt = {dt*1e15:.2f} fs. The '
            'step is accuracy-limited well before it is stability-limited on '
            'a heterogeneous stack; lower `safety` (default 0.05) or pass a '
            'smaller `dt` explicitly.')
    return out
