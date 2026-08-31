# ARCHIVE -- FROZEN. Do not edit, do not extend.
#
# The bridge as it stood before the switchless/tabulated rewrite. It reads the
# toolbox's lambdified material strings by CLASSIFYING them -- probing each one
# numerically and matching it against two hard-coded functional forms (a
# pairwise coupling matrix, and Koopmans' rate equation, from which R and Tc
# are fitted). bridge.py now tabulates the lambdas instead, which needs no
# knowledge of their form at all.
#
# Kept so that scripts written against this API keep running: the old
# get_temp_map signature (cs_scale / m_tab / cs_m_tab / face_mode),
# get_temp_map_3tm, and the low-level read_structure / source_amplitude.
# Paired with heat_backup.py, which it imports -- the two are frozen together.
#
# New work goes in bridge.py.

# Run this document's Numba solvers directly from a udkm1Dsim Structure.
#
# The toolbox describes a sample as a Structure of UnitCells carrying property
# STRINGS, which it lambdifies and feeds to a Radau integrator. Our solvers
# want flat per-cell arrays and uniform lookup tables. This module is the
# translation, so an existing udkm1Dsim script can switch to the fast solver
# by replacing one call:
#
#     temp_map, _ = h.get_temp_map(delays, init_temp)      # toolbox, Radau
#     temp_map    = udkm_backend.temp_map(h, delays, init_temp)   # this note
#
# HOW THE PROPERTIES ARE READ. The toolbox's lambdas are probed NUMERICALLY
# rather than parsed as text: each one is evaluated on test temperatures and
# matched against the forms our kernels implement. That is robust to
# formatting, and it fails loudly on a form we do not support instead of
# silently mis-reading it. Three forms are recognised:
#
#   heat capacity      c_k(T_k)                      -> sampled onto T_tab
#   conductivity       kappa_k(T_k)                  -> sampled onto T_tab
#                      kappa_k = kappa_0 T_k/T_j     -> Drude, k_div[k] = j
#   coupling           sum_j G_kj (T_j - T_k)        -> G_kj by differentiation
#                      Koopmans' dm/dt (see below)   -> M3TM, handled by
#                                                       run_crank_nicolson_m3tm
#
# The last one is why this module exists at all. Real material files implement
# the M3TM by declaring a third "subsystem" whose heat capacity is 1/rho (so
# its equation reads dT_2/dt = coupling) and whose coupling string is the
# Koopmans rate equation with T_2 standing in for the magnetization. That is a
# rate equation wearing a temperature's clothes, and it is detected here by
# its signature rather than by its name.

import numpy as np

from . import heat_backup as hs

PAIRWISE, KOOPMANS = 0, 1


def _probe(fn, T_vec):
    """Evaluate a toolbox property lambda, which may take either the scalar
    temperature of its own subsystem or the full K-vector.

    Overflow is suppressed on purpose: classification deliberately probes
    lambdas outside their physical domain (a magnetization slot fed a
    temperature, say), and those evaluations are meant to be rejected, not
    warned about.
    """
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        try:
            return float(fn(T_vec[0]))
        except (TypeError, IndexError):
            return float(fn(np.asarray(T_vec, dtype=float)))


def _needs_vector(fn, K):
    try:
        fn(300.0)
        return False
    except (TypeError, IndexError):
        return True


def classify_conductivity(fn, k, K, tol=1e-9):
    """Return ('own', None) or ('drude', j, kappa_0).

    Drude fingerprint: kappa is proportional to T_k and inversely proportional
    to exactly one other T_j, i.e. kappa*T_j/T_k is the same constant at
    several probe points. Nothing is assumed about how the string was written.
    """
    if not _needs_vector(fn, K):
        return ('own', None, None)
    for j in range(K):
        if j == k:
            continue
        consts = []
        for Tk, Tj in ((400.0, 300.0), (1500.0, 350.0), (800.0, 600.0)):
            T = np.full(K, 300.0)
            T[k], T[j] = Tk, Tj
            consts.append(_probe(fn, T) * Tj / Tk)
        if np.ptp(consts) <= tol * max(abs(consts[0]), 1.0):
            return ('drude', j, consts[0])
    raise ValueError(f'subsystem {k}: conductivity depends on other subsystems '
                     'in a form this backend does not implement (only the '
                     'Drude ratio kappa_0 T_k/T_j is supported)')


def classify_coupling(fns, K, T0=300.0, tol=1e-6):
    """Classify the K coupling lambdas of one material.

    Returns (PAIRWISE, G) with G the (K, K) exchange matrix, or
    (KOOPMANS, (R, Tc, k_m)) where k_m is the subsystem index standing in for
    the magnetization.

    Pairwise test: G_kj = -d f_k / d T_k contributions recovered by finite
    differences at T0, then the linear model sum_j G_kj (T_j - T_k) is checked
    against the true lambda at several random temperature vectors. A model
    that only fits at the probe point is rejected.
    """
    rng = np.random.default_rng(0)
    G = np.zeros((K, K))
    h = 1e-3
    for k in range(K):
        for j in range(K):
            if j == k:
                continue
            Tp, Tm = np.full(K, T0), np.full(K, T0)
            Tp[j] += h
            Tm[j] -= h
            G[k, j] = (_probe(fns[k], Tp) - _probe(fns[k], Tm)) / (2 * h)
    ok = True
    for _ in range(6):
        T = T0 + rng.uniform(-50.0, 400.0, K)
        for k in range(K):
            model = sum(G[k, j] * (T[j] - T[k]) for j in range(K) if j != k)
            true = _probe(fns[k], T)
            if abs(model - true) > tol * max(abs(true), 1.0):
                ok = False
    if ok:
        return PAIRWISE, G

    # not pairwise: look for the Koopmans rate equation on one subsystem.
    # dm/dt = R m (T_p/Tc) [1 - m coth(m Tc/T_e)] is identified by fitting R
    # and Tc from two probe points and then verifying the whole functional
    # form -- so a different nonlinear coupling will not be mistaken for it.
    for k_m in range(K):
        for k_e in range(K):
            for k_p in range(K):
                if len({k_m, k_e, k_p}) < 3:
                    continue
                fit = _fit_koopmans(fns[k_m], K, k_m, k_e, k_p)
                if fit is not None:
                    return KOOPMANS, (fit[0], fit[1], k_m, k_e, k_p)
    raise ValueError('coupling is neither pairwise nor the Koopmans rate '
                     'equation; this backend cannot translate it')


def _fit_koopmans(fn, K, k_m, k_e, k_p, tol=1e-6):
    """Recover (R, Tc) from a lambda believed to be Koopmans' dm/dt, then
    verify. Returns None if the form does not match."""
    def f(m, Te, Tp):
        T = np.empty(K)
        T[k_m], T[k_e], T[k_p] = m, Te, Tp
        for i in range(K):
            if i not in (k_m, k_e, k_p):
                T[i] = 300.0
        return _probe(fn, T)

    # At m -> 0 the bracket is 1 - Te/Tc, so f/(m Tp) = (R/Tc)(1 - Te/Tc):
    # two electron temperatures give two equations for R and Tc.
    m0, Tp0 = 1e-6, 400.0
    try:
        a1 = f(m0, 500.0, Tp0) / (m0 * Tp0)
        a2 = f(m0, 1000.0, Tp0) / (m0 * Tp0)
    except Exception:
        return None
    if not np.isfinite(a1) or not np.isfinite(a2) or a1 == a2:
        return None
    # a(Te) = (R/Tc) - (R/Tc^2) Te  is linear in Te
    slope = (a2 - a1) / (1000.0 - 500.0)
    intercept = a1 - slope * 500.0
    if slope >= 0 or intercept <= 0:
        return None
    Tc = -intercept / slope
    R = intercept * Tc
    if not (0 < Tc < 1e5) or not np.isfinite(R):
        return None
    for m, Te, Tp in ((0.9, 800.0, 400.0), (0.5, 1500.0, 350.0),
                      (0.2, 400.0, 320.0)):
        pred = hs.koopmans_dmdt(m, Te, Tp, R, Tc)
        if abs(pred - f(m, Te, Tp)) > tol * max(abs(pred), 1e-30):
            return None
    return R, Tc


def read_structure(S, K):
    """Flatten a udkm1Dsim Structure into the arrays our kernels take.

    Returns a dict with the geometry (dz, hf, dP, dE, d_mid, thickness, rho,
    mat), the per-material property tables on a uniform T_tab, the Drude
    selector k_div, and -- if the sample declares one -- the M3TM parameters.
    """
    idx, _, _ = S.get_layer_vectors()
    mat = np.asarray(idx, dtype=np.int64)
    _, _, d_mid = S.get_distances_of_layers(False)
    thickness = S.get_layer_property_vector('_thickness')
    rho = S.get_layer_property_vector('_density')
    caps = S.get_layer_property_vector('heat_capacity')
    conds = S.get_layer_property_vector('therm_cond')
    cpls = S.get_layer_property_vector('sub_system_coupling')

    first = {}                      # one representative cell per material
    for i, m in enumerate(mat):
        first.setdefault(int(m), i)
    n_mat = len(first)

    T_tab = np.linspace(250.0, 8000.0, 8192)
    c_tab = np.zeros((K, n_mat, len(T_tab)))
    k_tab = np.zeros((K, n_mat, len(T_tab)))
    k_div = np.full(8, -1, dtype=np.int64)
    G_mat = np.zeros((n_mat, K, K))
    m3tm = None

    for m, i in sorted(first.items()):
        for k in range(K):
            c_tab[k, m] = [_probe(caps[i][k], np.full(K, t)) for t in T_tab]
            kind, j, k0 = classify_conductivity(conds[i][k], k, K)
            if kind == 'drude':
                k_tab[k, m] = k0
                if k_div[k] >= 0 and k_div[k] != j:
                    raise ValueError('inconsistent Drude divisor across materials')
                k_div[k] = j
            else:
                k_tab[k, m] = [_probe(conds[i][k], np.full(K, t)) for t in T_tab]
        kind, payload = classify_coupling(cpls[i], K)
        if kind == PAIRWISE:
            G_mat[m] = payload
        else:
            R, Tc, k_m, k_e, k_p = payload
            m3tm = dict(R=R, Tc=Tc, k_m=k_m, k_e=k_e, k_p=k_p)
            # the e-p block still has to be read; it is pairwise on its own
            sub = [k for k in range(K) if k != k_m]
            for k in sub:
                for j in sub:
                    if j == k:
                        continue
                    Tp_, Tm_ = np.full(K, 300.0), np.full(K, 300.0)
                    Tp_[j] += 1e-3
                    Tm_[j] -= 1e-3
                    G_mat[m, k, j] = (_probe(cpls[i][k], Tp_)
                                      - _probe(cpls[i][k], Tm_)) / 2e-3

    g_tab = np.zeros((K, K, n_mat, len(T_tab)))
    for m in range(n_mat):
        for a in range(K):
            for b in range(K):
                g_tab[a, b, m] = G_mat[m, a, b]

    dz, hf, dP, dE = hs.midpoint_grid(d_mid, thickness)
    return dict(mat=mat, d_mid=d_mid, thickness=thickness, rho=rho,
                dz=dz, hf=hf, dP=dP, dE=dE, T_tab=T_tab, c_tab=c_tab,
                k_tab=k_tab, g_tab=g_tab, k_div=k_div, m3tm=m3tm,
                n_mat=n_mat, K=K)


def source_amplitude(h, d_mid, thickness, fluence_Jm2, theta_deg, sigma_s):
    """Peak volumetric source S(z) [W/m^3] from the toolbox's own absorption
    profile, so the two solvers are driven by an identical dA/dz."""
    dAdz, _, _, _ = h.get_multilayers_absorption_profile(d_mid)
    F = fluence_Jm2 * np.sin(np.deg2rad(theta_deg))
    return dAdz * F / (np.sqrt(2.0 * np.pi) * sigma_s), float(np.sum(dAdz * thickness))


# ---------------------------------------------------------------------------
# Drop-in replacement for udkm1Dsim's Heat.get_temp_map
# ---------------------------------------------------------------------------


def _broadcast_init_temp(init_temp, n):
    """Expand a scalar or single-row initial temperature to one row per cell.

    The toolbox documents init_temp as "float, Quantity, or ndarray", and a
    bare scalar arrives here as a (1, K) array after atleast_2d. The kernels
    index it as (K, n_cells) and Numba does not bounds-check, so a scalar used
    to be read off the end of a one-element array -- silently, and with
    plausible-looking results. Every script in this document happens to pass a
    full (n, K) array, which is why it never surfaced; going through the
    HeatNumba class makes the scalar path reachable from the public API.
    """
    if init_temp.shape[0] == n:
        return init_temp
    if init_temp.shape[0] == 1:
        return np.repeat(init_temp, n, axis=0)
    raise ValueError(
        f'init_temp has {init_temp.shape[0]} rows but the structure has {n} '
        'cells; pass a scalar, one row, or one row per cell')


def get_temp_map(h, delays, init_temp, dt='auto', n_picard=2,
                 face_mode=hs.HARMONIC, cs_m_tab=None, m_tab=None,
                 cs_scale=0.0, verbose=True, on_step=None):
    """Same call, same return shape, different integrator.

        temp_map, _ = h.get_temp_map(delays, init_temp)      # toolbox, Radau
        temp_map    = get_temp_map(h, delays, init_temp)     # this, Numba CN

    Returns (len(delays), n_layers, K), with each subsystem in the column the
    toolbox would put it in -- including a magnetization column, when the
    sample declares the M3TM through a coupling string.

    Everything is taken from `h`: its Structure, its excitation, its boundary
    conditions and its own absorption profile. Nothing is restated, so the
    material files remain the single source of truth for both routes.

    cs_scale > 0 adds the magnetic heat capacity c_s(m) (supplied via m_tab /
    cs_m_tab) to the phonon bath, which the M3TM otherwise lacks; leave it at
    0 to reproduce the model exactly as the material file specifies it.

    dt defaults to 'auto', which resolves the pulse finely and the slow tail
    coarsely (see auto_step); pass a float for a fixed step instead.

    PULSE WIDTH 0. The toolbox treats it as instantaneous deposition. A
    fixed-step solver cannot, so the pulse is replaced by a Gaussian of
    sigma = 4*dt -- a few femtoseconds, far below every other time scale in
    the problem, but not literally zero. Reported when it happens.
    """
    # .magnitude alone is a trap: udkm1Dsim scripts pass delays in ps, and
    # the bare magnitude would put the whole grid 1e12 out -- which shows up
    # as an absurd step count, not as a wrong answer.
    delays = np.atleast_1d(_in(delays, 's'))
    init_temp = np.atleast_2d(np.asarray(init_temp, dtype=float))
    K = init_temp.shape[1]

    # Heat.excitation hands back pint Quantities in display units (mJ/cm^2,
    # ps, deg); convert explicitly rather than trusting whatever they are in.
    exc = h.excitation
    fluence = float(np.sum(_in(exc['fluence'], 'J/m**2')))
    t0 = float(np.atleast_1d(_in(exc['delay_pump'], 's'))[0])
    fwhm = float(np.atleast_1d(_in(exc['pulse_width'], 's'))[0])
    theta_deg = float(np.atleast_1d(_in(exc['theta'], 'deg'))[0])
    backside = bool(exc.get('backside', False))

    d = read_structure(h.S, K)
    n = len(d['mat'])
    init_temp = _broadcast_init_temp(init_temp, n)

    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    if sigma <= 0.0:
        sigma = 4.0 * dt
        if verbose:
            print(f'note: pulse_width = 0 replaced by a Gaussian of '
                  f'sigma = {sigma*1e15:.1f} fs (a fixed-step solver cannot '
                  f'deposit instantaneously)')

    dAdz, _, _, _ = h.get_multilayers_absorption_profile(d['d_mid'],
                                                        backside=backside)
    F = fluence * np.sin(np.deg2rad(theta_deg))
    S_amp = dAdz * F / (np.sqrt(2.0 * np.pi) * sigma)

    bc = getattr(h, 'boundary_conditions', {}) or {}
    BC = (_bc_type(bc.get('top_type', 'isolator')),
          _bc_type(bc.get('bottom_type', 'isolator')),
          float(getattr(bc.get('top_value', 0.0), 'magnitude', bc.get('top_value', 0.0) or 0.0)),
          float(getattr(bc.get('bottom_value', 0.0), 'magnitude', bc.get('bottom_value', 0.0) or 0.0)))

    out = np.empty((len(delays), n, K))
    m3 = d['m3tm']
    keep_all = list(range(K)) if m3 is None else \
        [k for k in range(K) if k != m3['k_m']]
    if isinstance(dt, str):
        dt_fine, dt_coarse = auto_step(d, keep_all, sigma)
        if verbose:
            print(f'step size: {dt_fine*1e15:.2f} fs through the pulse, '
                  f'{dt_coarse*1e15:.1f} fs after')
    else:
        dt_fine = dt_coarse = float(dt)
    t_start = min(delays[0], t0 - 6.0 * sigma)
    t_switch = t0 + 6.0 * sigma
    if m3 is None:
        T = np.ascontiguousarray(init_temp.T.copy())
        args = (d['dz'], d['hf'], d['dP'], d['dE'], d['rho'], d['mat'],
                d['T_tab'], d['c_tab'], d['k_tab'], d['g_tab'], S_amp, t0,
                sigma, *BC, n_picard, face_mode, d['k_div'])
        _march(hs.run_crank_nicolson_ntm, (T,), delays, dt_fine, dt_coarse,
               t_switch, t_start, args, lambda: T.T.copy(), out)
    else:
        k_m, k_e, k_p = m3['k_m'], m3['k_e'], m3['k_p']
        keep = keep_all
        T = np.ascontiguousarray(init_temp[:, keep].T.copy())
        m = np.ascontiguousarray(init_temp[:, k_m].copy())
        is_mag = m > 0.0
        R_cell = np.where(is_mag, m3['R'], 0.0)
        Tc_cell = np.full(n, m3['Tc'])
        if m_tab is None or cs_m_tab is None:
            m_tab = np.linspace(0.0, 1.0, 4096)
            cs_m_tab = np.zeros_like(m_tab)
            cs_scale = 0.0
        # k_div indexes SUBSYSTEMS, and dropping the magnetization column
        # renumbers them -- remap rather than pass the full-K version, or the
        # Drude divisor would point at the wrong bath.
        k_div2 = np.full(8, -1, dtype=np.int64)
        for new_k, old_k in enumerate(keep):
            j = d['k_div'][old_k]
            if j >= 0 and j in keep:
                k_div2[new_k] = keep.index(j)
        args = (d['dz'], d['hf'], d['dP'], d['dE'], d['rho'], d['mat'],
                d['T_tab'], d['c_tab'][keep], d['k_tab'][keep],
                d['g_tab'][np.ix_(keep, keep)], S_amp, t0, sigma, *BC,
                m_tab, cs_m_tab, is_mag, R_cell, Tc_cell, n_picard,
                face_mode, cs_scale, k_div2[:len(keep)])

        def snapshot():
            frame = np.empty((n, K))
            for col, k in enumerate(keep):
                frame[:, k] = T[col]
            frame[:, k_m] = m
            return frame

        _march(hs.run_crank_nicolson_m3tm, (T, m), delays, dt_fine,
               dt_coarse, t_switch, t_start, args, snapshot, out, on_step=on_step)
    return out


def get_temp_map_3tm(h, delays, init_temp, G_es, cs_of_T, m_of_T, dt='auto',
                     n_picard=2, face_mode=hs.HARMONIC, verbose=True,
                     on_step=None):
    """Like get_temp_map, but for a GENUINE spin bath rather than the M3TM.

    Ni_111_3TM's third channel is Koopmans' rate equation wearing a
    three-temperature model's clothes (see get_temp_map's docstring); this
    function instead gives that channel a real temperature, a real heat
    capacity cs_of_T(T) and a real linear coupling G_es to the electrons, and
    solves all three baths with the same diffusion kernel as any other
    N-temperature problem (run_crank_nicolson_ntm) -- no rate equation
    anywhere.

    G_es       electron-spin coupling [W/(m^3 K)] -- a modelling choice, not
              read from the material file (it has none)
    cs_of_T    callable, spin heat capacity [J/(kg K)] at temperature T
    m_of_T     callable, equilibrium magnetization at temperature T -- applied
              to the SOLVED spin temperature once at the end, purely for
              reporting, so the returned array's magnetic column means the
              same thing ("magnetization") whichever model produced it

    `init_temp`'s magnetic-subsystem column is read the same way get_temp_map
    reads it -- a 0/1 marker locating the magnetic cells -- NOT as a starting
    temperature; internally it is replaced with the electron column's initial
    value, since a real bath needs a real starting temperature.

    Returns (len(delays), n_layers, K), spin column = magnetization, exactly
    like get_temp_map's M3TM branch, so calling code does not need to know
    which of the two models produced it.
    """
    delays = np.atleast_1d(_in(delays, 's'))
    init_temp = np.atleast_2d(np.asarray(init_temp, dtype=float))
    K = init_temp.shape[1]

    exc = h.excitation
    fluence = float(np.sum(_in(exc['fluence'], 'J/m**2')))
    t0 = float(np.atleast_1d(_in(exc['delay_pump'], 's'))[0])
    fwhm = float(np.atleast_1d(_in(exc['pulse_width'], 's'))[0])
    theta_deg = float(np.atleast_1d(_in(exc['theta'], 'deg'))[0])
    backside = bool(exc.get('backside', False))

    d = dict(read_structure(h.S, K))
    n = len(d['mat'])
    init_temp = _broadcast_init_temp(init_temp, n)

    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    if sigma <= 0.0:
        sigma = 4.0 * dt
        if verbose:
            print(f'note: pulse_width = 0 replaced by a Gaussian of '
                  f'sigma = {sigma*1e15:.1f} fs')

    dAdz, _, _, _ = h.get_multilayers_absorption_profile(d['d_mid'],
                                                        backside=backside)
    F = fluence * np.sin(np.deg2rad(theta_deg))
    S_amp = dAdz * F / (np.sqrt(2.0 * np.pi) * sigma)

    bc = getattr(h, 'boundary_conditions', {}) or {}
    BC = (_bc_type(bc.get('top_type', 'isolator')),
          _bc_type(bc.get('bottom_type', 'isolator')),
          float(getattr(bc.get('top_value', 0.0), 'magnitude', bc.get('top_value', 0.0) or 0.0)),
          float(getattr(bc.get('bottom_value', 0.0), 'magnitude', bc.get('bottom_value', 0.0) or 0.0)))

    m3 = d['m3tm']
    if m3 is None:
        raise ValueError('no M3TM-shaped coupling string found -- '
                         'get_temp_map_3tm needs one to locate the magnetic '
                         'subsystem, cells and material')
    k_m, k_e = m3['k_m'], m3['k_e']

    is_mag_cells = init_temp[:, k_m] > 0.0
    if not np.any(is_mag_cells):
        raise ValueError(f'init_temp column {k_m} is all zero -- it should '
                         'mark the magnetic cells, as for get_temp_map')
    mat_ids = d['mat'][is_mag_cells]
    if not np.all(mat_ids == mat_ids[0]):
        raise ValueError('magnetic cells span more than one material -- '
                         'get_temp_map_3tm assumes a single magnetic layer')
    mat_idx = int(mat_ids[0])

    # Replace the disguised M3TM channel with a real bath: a heat capacity,
    # zero conductivity (no spin diffusion -- the same choice made throughout
    # this document), and a genuine coupling to the electrons. Other
    # materials' channels are untouched (already inert: c = 1/rho, kappa = 0,
    # G = 0, from the _3TM promotion in stack.py).
    d['c_tab'] = np.copy(d['c_tab'])
    d['k_tab'] = np.copy(d['k_tab'])
    d['g_tab'] = np.copy(d['g_tab'])
    d['c_tab'][k_m, mat_idx] = cs_of_T(d['T_tab'])
    d['k_tab'][k_m, mat_idx] = 0.0
    d['g_tab'][k_e, k_m, mat_idx] = G_es
    d['g_tab'][k_m, k_e, mat_idx] = G_es

    keep_all = list(range(K))
    if isinstance(dt, str):
        dt_fine, dt_coarse = auto_step(d, keep_all, sigma)
        if verbose:
            print(f'step size: {dt_fine*1e15:.2f} fs through the pulse, '
                  f'{dt_coarse*1e15:.1f} fs after')
    else:
        dt_fine = dt_coarse = float(dt)
    t_start = min(delays[0], t0 - 6.0 * sigma)
    t_switch = t0 + 6.0 * sigma

    # The marker column becomes a real initial temperature: everything starts
    # at the same temperature as the electrons (T_init), not at "0 or 1".
    init_local = np.array(init_temp, dtype=float, copy=True)
    init_local[:, k_m] = init_temp[:, 0]
    T = np.ascontiguousarray(init_local.T.copy())

    args = (d['dz'], d['hf'], d['dP'], d['dE'], d['rho'], d['mat'],
            d['T_tab'], d['c_tab'], d['k_tab'], d['g_tab'], S_amp, t0, sigma,
            *BC, n_picard, face_mode, d['k_div'])
    out = np.empty((len(delays), n, K))
    _march(hs.run_crank_nicolson_ntm, (T,), delays, dt_fine, dt_coarse,
           t_switch, t_start, args, lambda: T.T.copy(), out)

    # The spin column held a real temperature during the solve; convert it to
    # a magnetization once at the end, zero outside the magnetic layer, so it
    # means the same thing the M3TM's magnetization column means.
    out[:, :, k_m] = np.where(is_mag_cells[None, :], m_of_T(out[:, :, k_m]), 0.0)
    return out


def _in(value, unit):
    """Magnitude of a pint Quantity in `unit`; passes plain numbers through."""
    try:
        return np.asarray(value.to(unit).magnitude, dtype=float)
    except AttributeError:
        return np.asarray(value, dtype=float)


def auto_step(d, keep, sigma, T_ref=300.0, safety=50.0, dt_cap=5e-14):
    """Pick (dt_fine, dt_coarse) from the physics rather than the output grid.

    Crank-Nicolson is unconditionally stable, so the step is set by accuracy,
    and the two things that need resolving are different by three orders:

      during the pulse   the Gaussian itself      -> dt_fine = sigma/20
      after it           the fastest bath coupling -> dt_coarse = tau_min/safety
                         tau_k = rho c_k / sum_j G_kj, evaluated at T_ref
                         because C_e grows with T_e and tau is shortest cold

    A 110 ps window at a flat 1 fs is 110,000 steps; split this way it is a
    few thousand, for a second-order error of (dt/tau)^2 ~ 1e-4.
    """
    T_tab, c_tab, g_tab = d['T_tab'], d['c_tab'], d['g_tab']
    i_ref = int(np.argmin(np.abs(T_tab - T_ref)))
    rho_of_mat = {}
    for cell, m in enumerate(d['mat']):
        rho_of_mat.setdefault(int(m), d['rho'][cell])
    tau_min = np.inf
    for k in keep:
        for m, rho_m in rho_of_mat.items():
            G = sum(g_tab[k, j, m, i_ref] for j in keep if j != k)
            if G <= 0:
                continue
            C = rho_m * c_tab[k, m, i_ref]
            if C > 0:
                tau_min = min(tau_min, C / G)
    dt_fine = sigma / 20.0
    dt_coarse = dt_cap if not np.isfinite(tau_min) else min(tau_min / safety, dt_cap)
    return dt_fine, max(dt_coarse, dt_fine)


def _bc_type(kind):
    """udkm1Dsim boundary keyword -> heat_solver flag."""
    if isinstance(kind, str):
        return hs.DIRICHLET if kind.lower().startswith('temp') else hs.INSULATED
    return hs.DIRICHLET if int(kind) == 1 else hs.INSULATED


def _march(run, state, delays, dt_fine, dt_coarse, t_switch, t_start,
           args, snapshot, out, on_step=None):
    """Step `run` across the delay grid, recording a snapshot at each point.

    Integration begins at t_start -- a few sigma before the pulse -- so its
    leading edge is captured even when the first requested delay sits inside
    it. Two step sizes are used, fine up to t_switch and coarse after; a
    single exact partial step closes each segment so simulated time lands on
    the requested delay rather than drifting past it.

    `on_step` is called once per output delay. This loop is the only
    Python-level iteration in the solve and its trip count is known up front,
    which makes it the honest place to drive a progress bar -- unlike the
    toolbox's approach of threading a mutable list into the ODE right-hand
    side, which cannot know the total, moves backwards when the integrator
    rejects a step, and raises TypeError when the bar is switched off.
    """
    run(*[np.copy(s) for s in state], 1, dt_fine, t_start, *args)   # JIT warmup
    total = (t_switch - t_start) / dt_fine + \
            max(0.0, delays[-1] - max(t_switch, t_start)) / dt_coarse
    if total > 5e7:
        raise ValueError(
            f'{total:.3g} steps would be needed for a '
            f'{(delays[-1]-t_start)*1e12:.3g} ps window -- check that `delays` '
            'carries the units you think it does, and that dt is sensible.')

    eps = 1e-21
    t_act = t_start
    for k in range(len(delays)):
        t_tgt = delays[k]
        while t_tgt - t_act > eps:
            fine = t_act < t_switch - eps
            dt = dt_fine if fine else dt_coarse
            seg_end = min(t_tgt, t_switch) if fine else t_tgt
            steps = int((seg_end - t_act) / dt)        # floor: never overshoot
            if steps > 0:
                run(*state, steps, dt, t_act, *args)
                t_act += steps * dt
            rem = seg_end - t_act
            if rem > eps:
                run(*state, 1, rem, t_act, *args)      # exact partial step
                t_act = seg_end
        out[k] = snapshot()
        if on_step is not None:
            on_step()
    return out


# ---------------------------------------------------------------------------
# Drop-in replacement for udkm1Dsim's PhononNum.get_strain_map
# ---------------------------------------------------------------------------


def get_strain_map(Pnum, delays, temp_map, delta_temp_map, dt=None,
                   n_pml=0, pml_strength=1.0, safety=0.05, verbose=True,
                   on_step=None):
    """Same call, same return shape, different integrator.

        strain_map = Pnum.get_strain_map(delays, temp_map, delta_temp)  # Radau
        strain_map = get_strain_map(Pnum, delays, temp_map, delta_temp) # Verlet

    Returns (len(delays), n_layers) as the toolbox does. The thermal stress is
    built by the TOOLBOX's own calc_sticks_from_temp_map and
    calc_force_from_heat -- only the ODE integration is replaced, so the
    material files remain the single source of truth and any difference is
    attributable to the integrator alone.

    n_pml > 0 appends that many absorbing cells of the sample's last material
    (see phonon_solver.build_pml), letting the physical substrate be cut back
    to whatever the acoustics no longer needs. It absorbs SOUND only: the
    substrate still has to be long enough for the heat problem, which is a
    separate and easily-forgotten check.
    """
    import phonon_solver as ps

    delays = np.atleast_1d(_in(delays, 's'))
    S = Pnum.S
    L = S.get_number_of_layers()

    masses = S.get_layer_property_vector('_mass_unit_area')
    thicknesses = S.get_layer_property_vector('_thickness')
    spring_consts = S.get_layer_property_vector('spring_const')
    damping = S.get_layer_property_vector('_phonon_damping')

    temp_map, delta_temp_map = Pnum.check_temp_maps(temp_map, delta_temp_map,
                                                    delays)
    sticks, sticks_sub_systems = Pnum.calc_sticks_from_temp_map(temp_map,
                                                               delta_temp_map)
    F_heat = type(Pnum).calc_force_from_heat(sticks, spring_consts)   # (L, M)

    m, k_all, d, sigma, omega_0, n_phys = ps.build_pml(
        masses, spring_consts, thicknesses, n_pml, pml_strength)
    k = np.ascontiguousarray(k_all[:, 0] if k_all.ndim > 1 else k_all)
    n = len(m)
    if k_all.ndim > 1 and k_all.shape[1] > 1 and np.any(k_all[:, 1:] != 0):
        raise NotImplementedError(
            'anharmonic spring constants (order > 1) are not implemented in '
            'this solver; use the toolbox for that sample')

    gamma = np.zeros(n)
    gamma[:n_phys] = damping
    F = np.zeros((n, F_heat.shape[1]))
    F[:n_phys] = F_heat          # the absorber carries no thermal stress

    if dt is None:
        dt = ps.cfl_step(k, m, safety)
    if verbose:
        print(f'phonon step {dt*1e15:.1f} fs '
              f'({(delays[-1]-delays[0])/dt:.0f} steps'
              + (f', {n_pml} PML cells' if n_pml else '') + ')')

    x = np.zeros(n)
    v = np.zeros(n)
    Phi = np.zeros(n)
    Psi = np.zeros(n)
    use_pml = n_pml > 0

    ps.run_strain(np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n), 1, dt,
                  delays[0], k, m, gamma, F, delays, sigma, omega_0, use_pml)

    out = np.empty((len(delays), n_phys))
    t_act = delays[0]
    for j in range(len(delays)):
        # integer steps, then ONE exact partial step so the snapshot lands on
        # the requested delay. Without it each sample sits up to dt/2 away,
        # which on an oscillation of picosecond period is an O(dt) error that
        # masks the integrator's own second-order convergence.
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
        out[j, :-1] = (x[1:n_phys] - x[:n_phys - 1]) / d[:n_phys - 1]
        out[j, -1] = 0.0
        if on_step is not None:
            on_step()
    if not np.all(np.isfinite(out)):
        raise FloatingPointError(
            f'the strain integration diverged at dt = {dt*1e15:.2f} fs. The '
            'step is accuracy-limited well before it is stability-limited on '
            'a heterogeneous stack; lower `safety` (default 0.05) or pass a '
            'smaller `dt` explicitly.')
    return out
