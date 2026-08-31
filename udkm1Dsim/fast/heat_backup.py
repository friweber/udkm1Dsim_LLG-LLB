# ARCHIVE -- FROZEN. Do not edit, do not extend.
#
# The heat kernel as it stood before the switchless/tabulated rewrite, kept so
# that scripts written against the old API keep running and so the new solver
# can be differenced against it on the same Structure. Its partner is
# bridge_backup.py; the two are a matched pair and only make sense together.
#
# What lives here and NOT in heat.py: the single-temperature entry points
# (run_backward_euler / run_crank_nicolson / run_forward_euler), the explicit
# n-temperature stepper, the separate M3TM kernel with its cs_scale magnetic
# heat capacity, koopmans_dmdt, and the k_div Drude selector. Every one of
# those is either a degenerate case of the new generic stepper or a comparison
# mode that belonged to the teaching document rather than to the physics.
#
# New work goes in heat.py.

# Shared 1D heat-diffusion solver library for the heat_sim teaching scripts.
#
# This is the draft of the "real" solver: every numerical building block that the
# teaching scripts (and, later, the production udkm1Dsim replacement) need appears
# here ONCE, as a small named, Numba-compiled function, motivated and explained in
# documentation/fast_udkm1Dsim.tex. It is a deliberate, approved shared module (the
# fourth, after plot_style.py and the two udkm_reference_*.py caches) -- the teaching
# scripts import from it rather than each carrying a private copy of the kernels.
#
# Design: the general geometry is a NON-UNIFORM finite-volume grid with per-cell
# density, per-cell material index, and temperature-dependent properties supplied as
# lookup tables. Every simpler case is a degenerate input:
#   - uniform grid            -> dz = hf constant, dP = dE = dx/2
#   - single material         -> one table row, mat = 0 everywhere
#   - constant property       -> a flat 2-point table
#   - constant coefficients   -> flat tables + Dirichlet BC (Chapter 1 bath problem)
# so the constant-coefficient Dirichlet-bath case and the temperature-dependent
# multilayer case run through exactly the same code.
#
# Material data (heat capacity, thermal conductivity) is supplied EITHER as an analytic
# law OR as a measured lookup table. Both are reduced, OUTSIDE the compiled kernel, to a
# temperature lookup table via sample_property(); the njit kernel only ever sees
# (T_tab, prop_tab) and interpolates with np.interp. This is the clean Numba pattern:
# Numba cannot take a plain Python lambda, and passing jitted functions forces
# recompilation per material law, whereas a table is agnostic to how the data was
# produced and costs a table-size-independent ~90 ns/lookup.

import numpy as np
from numba import njit

# Scheme / boundary-condition flags (ints, so they pass cleanly into njit).
BE = 0   # Backward Euler
CN = 1   # Crank-Nicolson
INSULATED = 0   # zero-flux Neumann: missing face flux dropped at the end
DIRICHLET = 1   # fixed temperature: identity row
# kappa_k read off T_k alone, for every subsystem -- the default. Sliced to K
# by the wrappers, so one constant serves any number of subsystems.
NO_DRUDE = np.full(8, -1, dtype=np.int64)
HARMONIC = 0    # face conductivity: width-weighted harmonic mean (correct)
DOWNWIND = 1    # face conductivity: udkm1Dsim's convention, k of the cell i+1


# --------------------------------------------------------------------------- #
# Material properties (outside-kernel table build + in-kernel lookup)
# --------------------------------------------------------------------------- #
def sample_property(law_or_data, T_tab):
    """Reduce an analytic law OR measured data to values on the shared T_tab.

    ``law_or_data`` is either a callable ``prop = law(T)`` (evaluated on T_tab) or a
    tuple ``(T_measured, prop_measured)`` (resampled onto T_tab by interpolation).
    Stack the returned rows (one per material, all on the SAME T_tab) into the 2-D
    tables passed to the kernel. T_tab must span the full temperature range the
    simulation reaches -- np.interp clamps to the endpoints outside it.
    """
    if callable(law_or_data):
        return np.asarray(law_or_data(T_tab), dtype=float)
    T_measured, prop_measured = law_or_data
    return np.interp(T_tab, np.asarray(T_measured, dtype=float),
                     np.asarray(prop_measured, dtype=float))


@njit(fastmath=True)
def _interp_uniform(x, T0, inv_dT, tab):
    """Linear interpolation of ``tab`` at ``x`` on a UNIFORM temperature grid.

    Same result as np.interp (endpoint-clamped, linear between nodes) but O(1):
    the uniform spacing turns the node lookup into an index computation instead of
    np.interp's O(log N) binary search. That binary search, called twice per cell
    per step, otherwise dominates the runtime and erases the speed advantage over
    the toolbox -- hence tables must be built on a uniform grid (np.linspace, as
    sample_property does).
    """
    m = len(tab)
    p = (x - T0) * inv_dT
    if p <= 0.0:
        return tab[0]
    if p >= m - 1:
        return tab[m - 1]
    i = int(p)
    f = p - i
    return tab[i] + f * (tab[i + 1] - tab[i])


@njit(fastmath=True)
def get_heat_capacity(T, T_tab, c_tab, mat, rho, out):
    """Volumetric heat capacity C_i = rho_i * c_i(T_i) per cell, into ``out``.

    c_tab is mass-specific c(T) [J/(kg K)], one row per material (on the uniform
    grid T_tab); rho is per-cell density. Keeping c and rho separate matches how
    materials are specified (a c(T) law plus a density) and lets density vary
    cell-by-cell in a multilayer.
    """
    T0 = T_tab[0]
    inv_dT = 1.0 / (T_tab[1] - T_tab[0])
    for i in range(len(T)):
        out[i] = rho[i] * _interp_uniform(T[i], T0, inv_dT, c_tab[mat[i]])
    return out


@njit(fastmath=True)
def get_thermal_conductivity(T, T_tab, k_tab, mat, out):
    """Thermal conductivity kappa_i(T_i) per cell, into ``out`` (uniform T_tab)."""
    T0 = T_tab[0]
    inv_dT = 1.0 / (T_tab[1] - T_tab[0])
    for i in range(len(T)):
        out[i] = _interp_uniform(T[i], T0, inv_dT, k_tab[mat[i]])
    return out


@njit(fastmath=True)
def get_thermal_conductivity_ratio(T_own, T_div, T_tab, k_tab, mat, out):
    """Drude electronic conductivity, which depends on TWO subsystems:

        kappa_e(T_e, T_p) = kappa_0 * T_e / T_p

    The free-electron result: the electronic thermal conductivity follows the
    electron temperature through the heat capacity and the phonon temperature
    through the scattering rate. It is the standard form in the
    two-temperature literature and the one real material files use (Ni:
    kappa_e = 81.4 * T_e/T_p). k_tab holds kappa_0 per material.

    Distinct from get_thermal_conductivity, which reads a subsystem's
    conductivity off its OWN temperature alone and cannot express this.
    """
    T0 = T_tab[0]
    inv_dT = 1.0 / (T_tab[1] - T_tab[0])
    for i in range(len(T_own)):
        k0 = _interp_uniform(T_own[i], T0, inv_dT, k_tab[mat[i]])
        out[i] = k0 * T_own[i] / T_div[i]
    return out


@njit(fastmath=True)
def get_face_conductivity(k, dP, dE, out):
    """Face conductivity between adjacent cells: width-weighted HARMONIC mean.

    Two cells in series behave like thermal resistances in series, so the correct
    face conductivity is the harmonic (not arithmetic) mean of the node values,
    weighted by the node-to-face distances dP, dE:

        k_face = (dP + dE) / (dP/k_left + dE/k_right).

    This vanishes when either side is zero, so heat cannot cross an insulating (or
    vanishing-conductivity) boundary -- the arithmetic mean 0.5*(k_left+k_right)
    would leak a spurious flux there. ``out`` has length len(k)-1 (one per face).
    """
    for i in range(len(k) - 1):
        kl, kr = k[i], k[i + 1]
        if kl <= 0.0 or kr <= 0.0:
            out[i] = 0.0
        else:
            out[i] = (dP[i] + dE[i]) / (dP[i] / kl + dE[i] / kr)
    return out


@njit(fastmath=True)
def get_face_conductivity_downwind(k, out):
    """udkm1Dsim's face convention, for comparison only: the flux between
    cells i and i+1 uses the DOWNWIND node's conductivity k[i+1] outright,
    with no averaging. Inside one smooth material this differs from the
    harmonic mean by O(dz) and is invisible; across a material interface the
    two disagree by the full conductivity contrast. Selected with
    face_mode=DOWNWIND, which the udkm1Dsim benchmark scripts use so that
    their diff isolates the TIME integration instead of re-measuring this
    known discretization difference. get_face_conductivity (the harmonic
    mean) is the physically correct choice and stays the default."""
    for i in range(len(k) - 1):
        out[i] = k[i + 1]
    return out


@njit(fastmath=True)
def _faces(face_mode, kap, dP, dE, out):
    if face_mode == DOWNWIND:
        return get_face_conductivity_downwind(kap, out)
    return get_face_conductivity(kap, dP, dE, out)


@njit(fastmath=True)
def gaussian_pulse(t, t0, sig):
    """Bare Gaussian time profile exp(-0.5*((t-t0)/sig)^2).

    The area normalization (1/(sqrt(2 pi) sig)) lives in the spatial source
    amplitude S(z), so this returns just the dimensionless time shape.
    """
    return np.exp(-0.5 * ((t - t0) / sig) ** 2)


# --------------------------------------------------------------------------- #
# Linear-system assembly (implicit schemes)
# --------------------------------------------------------------------------- #
@njit(fastmath=True)
def thomas_solve(a, b, c, d, x, cs, ds):
    """In-place tridiagonal (Thomas) solve of a x = d.

    a (sub, n-1), b (diag, n), c (super, n-1), d (rhs, n); result in x. cs, ds are
    scratch buffers (passed in so the per-step calls trigger no heap allocation).
    """
    n = len(d)
    cs[0] = c[0] / b[0]
    ds[0] = d[0] / b[0]
    for i in range(1, n - 1):
        m = b[i] - a[i - 1] * cs[i - 1]
        cs[i] = c[i] / m
        ds[i] = (d[i] - a[i - 1] * ds[i - 1]) / m
    ds[n - 1] = (d[n - 1] - a[n - 2] * ds[n - 2]) / (b[n - 1] - a[n - 2] * cs[n - 2])
    x[n - 1] = ds[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = ds[i] - cs[i] * x[i + 1]


@njit(fastmath=True)
def get_tridiagonal_elements(scheme, C, kface, dz, hf, T, rhs_src, dt,
                             bc_left, bc_right, val_left, val_right,
                             a, b, c, d):
    """Assemble one implicit step's tridiagonal system into a, b, c, d (in place).

    Finite-volume form on the (possibly non-uniform) grid. For interior cell i the
    east/west face conductances are
        g_e = dt * kface[i]   / (hf[i]   * dz[i] * C[i])     (i < n-1)
        g_w = dt * kface[i-1] / (hf[i-1] * dz[i] * C[i])     (i > 0)
    halved for Crank-Nicolson (scheme == CN), which also adds the old-level flux to
    the right-hand side. ``rhs_src[i]`` is the already-scaled source term
    dt * S_i / C_i for that cell (evaluated at the scheme's source time level).
    Insulated ends drop the missing face; Dirichlet ends overwrite the row with an
    identity so the node holds val_left / val_right.
    """
    n = len(T)
    for i in range(n):
        ge = dt * kface[i] / (hf[i] * dz[i] * C[i]) if i < n - 1 else 0.0
        gw = dt * kface[i - 1] / (hf[i - 1] * dz[i] * C[i]) if i > 0 else 0.0
        if scheme == CN:
            ge *= 0.5
            gw *= 0.5
        b[i] = 1.0 + gw + ge
        if scheme == CN:
            d[i] = (1.0 - gw - ge) * T[i] + rhs_src[i]
        else:
            d[i] = T[i] + rhs_src[i]
        if i < n - 1:
            c[i] = -ge
            if scheme == CN:
                d[i] += ge * T[i + 1]
        if i > 0:
            a[i - 1] = -gw
            if scheme == CN:
                d[i] += gw * T[i - 1]
    if bc_left == DIRICHLET:
        b[0] = 1.0
        c[0] = 0.0
        d[0] = val_left
    if bc_right == DIRICHLET:
        b[n - 1] = 1.0
        a[n - 2] = 0.0
        d[n - 1] = val_right


# --------------------------------------------------------------------------- #
# Time steppers (what the scripts call; graduate into the real solver)
# --------------------------------------------------------------------------- #
@njit(fastmath=True)
def _implicit_run(scheme, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                  T_tab, c_tab, k_tab, S_amp, t0, sig,
                  bc_left, bc_right, val_left, val_right, n_picard,
                  face_mode):
    """Shared driver for Backward Euler (scheme=BE) and Crank-Nicolson (scheme=CN).

    Each step: freeze the temperature-dependent coefficients at the current Picard
    estimate of the new profile (the old profile on the first pass), assemble, solve.
    n_picard=1 reproduces the coefficients-frozen-at-t^k scheme.
    """
    n = len(T)
    C = np.empty(n)
    kap = np.empty(n)
    kface = np.empty(n - 1)
    rhs = np.empty(n)
    a, c = np.empty(n - 1), np.empty(n - 1)
    b, d, x = np.empty(n), np.empty(n), np.empty(n)
    cs, ds = np.empty(n - 1), np.empty(n)
    Tg = np.empty(n)
    Ts = np.empty(n)
    for s in range(steps):
        # BE evaluates the source at the new level, CN at the midpoint.
        t_src = t_start + (s + 1.0) * dt if scheme == BE else t_start + (s + 0.5) * dt
        gt = gaussian_pulse(t_src, t0, sig)
        Tg[:] = T
        for _ in range(n_picard):
            for i in range(n):
                Ts[i] = 0.5 * (T[i] + Tg[i])
            get_heat_capacity(Ts, T_tab, c_tab, mat, rho, C)
            get_thermal_conductivity(Ts, T_tab, k_tab, mat, kap)
            _faces(face_mode, kap, dP, dE, kface)
            for i in range(n):
                rhs[i] = dt * S_amp[i] * gt / C[i]
            get_tridiagonal_elements(scheme, C, kface, dz, hf, T, rhs, dt,
                                     bc_left, bc_right, val_left, val_right,
                                     a, b, c, d)
            thomas_solve(a, b, c, d, x, cs, ds)
            Tg[:] = x
        T[:] = Tg
    return T


@njit(fastmath=True)
def run_backward_euler(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                       T_tab, c_tab, k_tab, S_amp, t0, sig,
                       bc_left, bc_right, val_left, val_right, n_picard=1,
                       face_mode=HARMONIC):
    return _implicit_run(BE, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                         T_tab, c_tab, k_tab, S_amp, t0, sig,
                         bc_left, bc_right, val_left, val_right, n_picard,
                         face_mode)


@njit(fastmath=True)
def run_crank_nicolson(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                       T_tab, c_tab, k_tab, S_amp, t0, sig,
                       bc_left, bc_right, val_left, val_right, n_picard=1,
                       face_mode=HARMONIC):
    return _implicit_run(CN, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                         T_tab, c_tab, k_tab, S_amp, t0, sig,
                         bc_left, bc_right, val_left, val_right, n_picard,
                         face_mode)


@njit(fastmath=True)
def run_forward_euler(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                      T_tab, c_tab, k_tab, S_amp, t0, sig,
                      bc_left, bc_right, val_left, val_right,
                      face_mode=HARMONIC):
    """Explicit Forward Euler step. Conditionally stable; coefficients at the known
    (old) level, so no linear solve -- a direct per-cell update."""
    n = len(T)
    C = np.empty(n)
    kap = np.empty(n)
    kface = np.empty(n - 1)
    T_new = np.empty(n)
    for s in range(steps):
        gt = gaussian_pulse(t_start + s * dt, t0, sig)
        get_heat_capacity(T, T_tab, c_tab, mat, rho, C)
        get_thermal_conductivity(T, T_tab, k_tab, mat, kap)
        _faces(face_mode, kap, dP, dE, kface)
        for i in range(n):
            flux = 0.0
            if i < n - 1:
                flux += kface[i] * (T[i + 1] - T[i]) / hf[i]
            if i > 0:
                flux -= kface[i - 1] * (T[i] - T[i - 1]) / hf[i - 1]
            T_new[i] = T[i] + dt * (flux / dz[i] + S_amp[i] * gt) / C[i]
        if bc_left == DIRICHLET:
            T_new[0] = val_left
        if bc_right == DIRICHLET:
            T_new[n - 1] = val_right
        T[:] = T_new
    return T


# --------------------------------------------------------------------------- #
# Grid helpers (outside-kernel geometry setup)
# --------------------------------------------------------------------------- #
def uniform_grid(n, dx):
    """Geometry arrays (dz, hf, dP, dE) for a uniform grid of n cells, spacing dx.

    dz: control volumes (n); hf: node spacings (n-1); dP, dE: node-to-face
    half-distances (n-1). For a uniform grid dP = dE = dx/2 and hf = dx.
    """
    dz = np.full(n, dx)
    hf = np.full(n - 1, dx)
    dP = np.full(n - 1, dx / 2.0)
    dE = np.full(n - 1, dx / 2.0)
    return dz, hf, dP, dE


def midpoint_grid(d_mid, thickness):
    """Geometry arrays for a non-uniform cell-midpoint grid (e.g. a multilayer).

    d_mid: cell-centre positions (n); thickness: cell thicknesses / control volumes
    (n). Faces sit between midpoints: hf[i] = d_mid[i+1]-d_mid[i], and the
    node-to-face half-distances are half the respective cell thicknesses.
    """
    dz = np.asarray(thickness, dtype=float)
    hf = np.diff(np.asarray(d_mid, dtype=float))
    dP = dz[:-1] / 2.0
    dE = dz[1:] / 2.0
    return dz, hf, dP, dE


# ---------------------------------------------------------------------------
# N-temperature model (K coupled subsystems: e.g. electrons, phonons, spins)
#
# The state becomes T with shape (K, n): one temperature row per subsystem.
# Diffusion stays per-subsystem (K independent tridiagonal solves per step,
# reusing every single-temperature function above unchanged on row slices);
# the subsystems exchange energy only through the volumetric coupling term
#     C_k dT_k/dt = d/dz(kappa_k dT_k/dz) + S_k + sum_j G_kj (T_j - T_k),
# with per-material coupling parameters G_kj [W/(m^3 K)] that, like c and
# kappa, may be constants, analytic laws or measured lookup tables.
# The laser source S deposits into subsystem 0 (the electrons) only,
# matching udkm1Dsim's convention.
# ---------------------------------------------------------------------------

def build_subsystem_tables(laws, T_tab):
    """Property tables for K subsystems: laws[k][m] is the law of subsystem k
    in material m -- a callable, a (T_measured, prop_measured) tuple, or a
    plain constant. Returns a C-contiguous (K, n_mat, n_T) array whose slice
    [k] drops straight into get_heat_capacity / get_thermal_conductivity."""
    K, n_mat = len(laws), len(laws[0])
    tab = np.empty((K, n_mat, len(T_tab)))
    for k in range(K):
        for m in range(n_mat):
            law = laws[k][m]
            if np.isscalar(law):
                tab[k, m] = float(law)
            else:
                tab[k, m] = sample_property(law, T_tab)
    return np.ascontiguousarray(tab)


def build_coupling_tables(G_laws, T_tab):
    """Coupling tables: G_laws[m] is the K x K matrix of subsystem-coupling
    laws for material m (constants, callables or measured tuples -- same
    flexibility as the heat capacity). Returns a C-contiguous
    (K, K, n_mat, n_T) array. The diagonal is forced to zero and G_kj must
    equal G_jk (energy leaving one bath must arrive in the other)."""
    n_mat = len(G_laws)
    K = len(G_laws[0])
    tab = np.zeros((K, K, n_mat, len(T_tab)))
    for m in range(n_mat):
        for a in range(K):
            for b in range(K):
                if a == b:
                    continue
                law = G_laws[m][a][b]
                if np.isscalar(law):
                    tab[a, b, m] = float(law)
                else:
                    tab[a, b, m] = sample_property(law, T_tab)
    if not np.allclose(tab, np.swapaxes(tab, 0, 1)):
        raise ValueError('coupling matrix must be symmetric: G_kj == G_jk')
    return np.ascontiguousarray(tab)


@njit(fastmath=True)
def get_coupling(Ts, T_tab, g_tab, mat, Gp):
    """Per-cell coupling parameters G_kj, evaluated at the pair-midpoint
    temperature 0.5*(T_k + T_j). Using one shared temperature per pair keeps
    the exchange term exactly antisymmetric, so the coupling conserves
    energy to machine precision whatever the tables contain.
    Ts: (K, n); g_tab: (K, K, n_mat, n_T); Gp out: (K, K, n)."""
    K, n = Ts.shape
    T0 = T_tab[0]
    inv_dT = 1.0 / (T_tab[1] - T_tab[0])
    for a in range(K):
        for i in range(n):
            Gp[a, a, i] = 0.0   # no self-coupling
        for b in range(a + 1, K):
            for i in range(n):
                g = _interp_uniform(0.5 * (Ts[a, i] + Ts[b, i]),
                                    T0, inv_dT, g_tab[a, b, mat[i]])
                Gp[a, b, i] = g
                Gp[b, a, i] = g
    return Gp


@njit(fastmath=True)
def run_forward_euler_ntm(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                          T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                          bc_left, bc_right, val_left, val_right,
                          face_mode=HARMONIC):
    """Explicit update for K subsystems: same flux stencil as
    run_forward_euler per subsystem, plus the explicit coupling exchange.
    Stability now needs dt below BOTH the per-subsystem diffusion limit and
    the coupling relaxation times C_k / sum_j G_kj."""
    K, n = T.shape
    C = np.empty((K, n))
    kap = np.empty(n)
    kface = np.empty((K, n - 1))
    Gp = np.empty((K, K, n))
    T_new = np.empty((K, n))
    for s in range(steps):
        gt = gaussian_pulse(t_start + s * dt, t0, sig)
        get_coupling(T, T_tab, g_tab, mat, Gp)
        for k in range(K):
            get_heat_capacity(T[k], T_tab, c_tab[k], mat, rho, C[k])
            get_thermal_conductivity(T[k], T_tab, k_tab[k], mat, kap)
            _faces(face_mode, kap, dP, dE, kface[k])
        for k in range(K):
            for i in range(n):
                flux = 0.0
                if i < n - 1:
                    flux += kface[k, i] * (T[k, i + 1] - T[k, i]) / hf[i]
                if i > 0:
                    flux -= kface[k, i - 1] * (T[k, i] - T[k, i - 1]) / hf[i - 1]
                src = S_amp[i] * gt if k == 0 else 0.0
                cpl = 0.0
                for j in range(K):
                    cpl += Gp[k, j, i] * (T[j, i] - T[k, i])
                T_new[k, i] = T[k, i] + dt * (flux / dz[i] + src + cpl) / C[k, i]
            if bc_left == DIRICHLET:
                T_new[k, 0] = val_left
            if bc_right == DIRICHLET:
                T_new[k, n - 1] = val_right
        for k in range(K):
            for i in range(n):
                T[k, i] = T_new[k, i]
    return T


@njit(fastmath=True)
def _implicit_run_ntm(scheme, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                      T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                      bc_left, bc_right, val_left, val_right, n_picard,
                      face_mode, k_div):
    """Backward Euler / Crank-Nicolson for K subsystems. Per Picard pass:
    K independent tridiagonal solves built by the SAME
    get_tridiagonal_elements as the single-temperature case. The coupling
    enters in two pieces: the gain term sum_j G_kj T_j goes to the
    right-hand side (lagged over the Picard iteration), while the loss term
    (sum_j G_kj) T_k is folded point-implicitly into the diagonal -- one
    extra line that makes the coupling unconditionally stable however
    large G/C gets.

    k_div[k] >= 0 selects the Drude conductivity kappa_k = kappa_0 T_k/T_j
    with j = k_div[k] (see get_thermal_conductivity_ratio); k_div[k] < 0 reads
    kappa_k off T_k alone. Passing all -1 is the default everywhere else in
    this document and reproduces the earlier behaviour exactly."""
    K, n = T.shape
    C = np.empty((K, n))
    kap = np.empty(n)
    kface = np.empty(n - 1)
    Gp = np.empty((K, K, n))
    rhs = np.empty(n)
    a, c = np.empty(n - 1), np.empty(n - 1)
    b, d, x = np.empty(n), np.empty(n), np.empty(n)
    cs, ds = np.empty(n - 1), np.empty(n)
    Tg = np.empty((K, n))
    Ts = np.empty((K, n))
    theta = 0.5 if scheme == CN else 1.0
    for s in range(steps):
        t_src = t_start + (s + 1.0) * dt if scheme == BE else t_start + (s + 0.5) * dt
        gt = gaussian_pulse(t_src, t0, sig)
        for k in range(K):
            for i in range(n):
                Tg[k, i] = T[k, i]
        for _ in range(n_picard):
            for k in range(K):
                for i in range(n):
                    Ts[k, i] = 0.5 * (T[k, i] + Tg[k, i])
            get_coupling(Ts, T_tab, g_tab, mat, Gp)
            for k in range(K):
                get_heat_capacity(Ts[k], T_tab, c_tab[k], mat, rho, C[k])
                if k_div[k] >= 0:
                    get_thermal_conductivity_ratio(Ts[k], Ts[k_div[k]], T_tab,
                                                   k_tab[k], mat, kap)
                else:
                    get_thermal_conductivity(Ts[k], T_tab, k_tab[k], mat, kap)
                _faces(face_mode, kap, dP, dE, kface)
                for i in range(n):
                    src = S_amp[i] * gt if k == 0 else 0.0
                    gain_new = 0.0
                    loss = 0.0
                    cpl_old = 0.0
                    for j in range(K):
                        gain_new += Gp[k, j, i] * Tg[j, i]
                        loss += Gp[k, j, i]
                        cpl_old += Gp[k, j, i] * (T[j, i] - T[k, i])
                    if scheme == CN:
                        cpl = 0.5 * cpl_old + 0.5 * gain_new
                    else:
                        cpl = gain_new
                    rhs[i] = dt * (src + cpl) / C[k, i]
                get_tridiagonal_elements(scheme, C[k], kface, dz, hf, T[k],
                                         rhs, dt, bc_left, bc_right,
                                         val_left, val_right, a, b, c, d)
                for i in range(n):   # point-implicit coupling loss term
                    if i == 0 and bc_left == DIRICHLET:
                        continue
                    if i == n - 1 and bc_right == DIRICHLET:
                        continue
                    loss = 0.0
                    for j in range(K):
                        loss += Gp[k, j, i]
                    b[i] += theta * dt * loss / C[k, i]
                thomas_solve(a, b, c, d, x, cs, ds)
                for i in range(n):
                    Tg[k, i] = x[i]
        for k in range(K):
            for i in range(n):
                T[k, i] = Tg[k, i]
    return T


@njit(fastmath=True)
def run_backward_euler_ntm(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                           T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                           bc_left, bc_right, val_left, val_right, n_picard=2,
                           face_mode=HARMONIC, k_div=NO_DRUDE):
    return _implicit_run_ntm(BE, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                             T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                             bc_left, bc_right, val_left, val_right, n_picard,
                             face_mode, k_div[:T.shape[0]])


@njit(fastmath=True)
def run_crank_nicolson_ntm(T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                           T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                           bc_left, bc_right, val_left, val_right, n_picard=2,
                           face_mode=HARMONIC, k_div=NO_DRUDE):
    return _implicit_run_ntm(CN, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                             T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                             bc_left, bc_right, val_left, val_right, n_picard,
                             face_mode, k_div[:T.shape[0]])


# ---------------------------------------------------------------------------
# Microscopic three-temperature model (M3TM, Koopmans et al. 2010)
# ---------------------------------------------------------------------------
# Two temperature baths plus magnetization as an independent state variable.
# As usually written the model has no magnetic heat capacity, so the energy
# demagnetization costs never leaves the baths; run_crank_nicolson_m3tm
# repairs that by giving the magnetic layer's phonons c_s(m).
#
# A separate entry point rather than a flag on _implicit_run_ntm: that
# stepper's outputs are quoted as validation tripwires throughout the
# document, and the M3TM loop genuinely differs.


@njit(fastmath=True)
def koopmans_dmdt(m, T_e, T_p, R, Tc):
    """Koopmans' M3TM rate equation for the reduced magnetization:

        dm/dt = R m (T_p/Tc) [1 - m coth(m Tc/T_e)]

    Negative bracket (m decays) for T_e > Tc, positive (m recovers) below;
    zero on the Weiss curve m = tanh(m Tc/T_e).

    The m -> 0 limit is 0/0 and a strong pulse reaches it, since dm/dt is
    proportional to m and the ratio underflows before m does. coth(x) -> 1/x
    gives the finite limit 1 - T_e/Tc, used below the resolvable range;
    clamping the denominator to an epsilon instead inflates the bracket
    exactly where the dynamics are fastest.
    """
    x = m * Tc / T_e
    if x < 1e-8:
        bracket = 1.0 - T_e / Tc
    else:
        bracket = 1.0 - m / np.tanh(x)
    return R * m * (T_p / Tc) * bracket


def build_cs_of_m_table(cs_of_m, m_tab):
    """Tabulate a magnetization-dependent heat capacity c_s(m) [J/(kg K)] on
    the UNIFORM grid m_tab, for lookup by _interp_uniform in the kernel."""
    return np.asarray(cs_of_m(np.asarray(m_tab, dtype=float)), dtype=float)


@njit(fastmath=True)
def run_crank_nicolson_m3tm(T, m, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
                            T_tab, c_tab, k_tab, g_tab, S_amp, t0, sig,
                            bc_left, bc_right, val_left, val_right,
                            m_tab, cs_m_tab, is_mag, R_cell, Tc_cell,
                            n_picard=2, face_mode=HARMONIC, cs_scale=1.0,
                            k_div=NO_DRUDE):
    """Crank-Nicolson for the M3TM: two temperature baths plus magnetization,

        C_e dT_e/dt = d/dz(k_e dT_e/dz) + S(z,t) + G(T_p - T_e)
        C_p dT_p/dt = d/dz(k_p dT_p/dz)        + G(T_e - T_p),
        C_p -> rho [c_p(T_p) + cs_scale * c_s(m)]   in magnetic cells
        dm/dt = R m (T_p/Tc) [1 - m coth(m Tc/T_e)]

    T is (2, n) and m is (n,), both updated in place. The temperature half is
    run_crank_nicolson_ntm at K = 2 -- same tridiagonal assembly, same
    point-implicit coupling loss, same face conductivities.

    cs_scale = 0 recovers the standard M3TM, where demagnetization is
    energetically free; both variants come from this one kernel so they cannot
    drift apart. m advances explicitly at the Crank-Nicolson midpoint, which
    is safe rather than a compromise: R*dt ~ 1e-5 at dt = 2 fs, five orders
    inside the stability limit, while the stiff diffusion and coupling terms
    stay implicit.

    m_tab / cs_m_tab  uniform magnetization grid and c_s(m) sampled on it
    is_mag            per-cell flag for the cells carrying a spin system
    R_cell, Tc_cell   per-cell Koopmans rate and Curie temperature
    k_div             k_div[k] >= 0 selects the Drude conductivity
                      kappa_k = kappa_0 T_k/T_j with j = k_div[k]; < 0 reads
                      kappa_k off T_k alone. The electronic conductivity of a
                      real metal is the Drude form, and getting it wrong here
                      changes how far the hot electrons spread before they
                      couple to the lattice -- it is not a small correction.
    """
    K, n = T.shape
    C = np.empty((K, n))
    kap = np.empty(n)
    kface = np.empty(n - 1)
    Gp = np.empty((K, K, n))
    rhs = np.empty(n)
    a, c = np.empty(n - 1), np.empty(n - 1)
    b, d, x = np.empty(n), np.empty(n), np.empty(n)
    cs, ds = np.empty(n - 1), np.empty(n)
    Tg = np.empty((K, n))
    Ts = np.empty((K, n))
    m0 = m_tab[0]
    inv_dm = 1.0 / (m_tab[1] - m_tab[0])
    for s in range(steps):
        gt = gaussian_pulse(t_start + (s + 0.5) * dt, t0, sig)
        for k in range(K):
            for i in range(n):
                Tg[k, i] = T[k, i]
        for _ in range(n_picard):
            for k in range(K):
                for i in range(n):
                    Ts[k, i] = 0.5 * (T[k, i] + Tg[k, i])
            get_coupling(Ts, T_tab, g_tab, mat, Gp)
            for k in range(K):
                get_heat_capacity(Ts[k], T_tab, c_tab[k], mat, rho, C[k])
                if k == 1:      # phonons carry the spin heat capacity
                    for i in range(n):
                        if is_mag[i]:
                            C[k, i] += cs_scale * rho[i] * _interp_uniform(
                                m[i], m0, inv_dm, cs_m_tab)
                if k_div[k] >= 0:
                    get_thermal_conductivity_ratio(Ts[k], Ts[k_div[k]], T_tab,
                                                   k_tab[k], mat, kap)
                else:
                    get_thermal_conductivity(Ts[k], T_tab, k_tab[k], mat, kap)
                _faces(face_mode, kap, dP, dE, kface)
                for i in range(n):
                    src = S_amp[i] * gt if k == 0 else 0.0
                    gain_new = 0.0
                    cpl_old = 0.0
                    for j in range(K):
                        gain_new += Gp[k, j, i] * Tg[j, i]
                        cpl_old += Gp[k, j, i] * (T[j, i] - T[k, i])
                    rhs[i] = dt * (src + 0.5 * cpl_old + 0.5 * gain_new) / C[k, i]
                get_tridiagonal_elements(CN, C[k], kface, dz, hf, T[k],
                                         rhs, dt, bc_left, bc_right,
                                         val_left, val_right, a, b, c, d)
                for i in range(n):   # point-implicit coupling loss term
                    if i == 0 and bc_left == DIRICHLET:
                        continue
                    if i == n - 1 and bc_right == DIRICHLET:
                        continue
                    loss = 0.0
                    for j in range(K):
                        loss += Gp[k, j, i]
                    b[i] += 0.5 * dt * loss / C[k, i]
                thomas_solve(a, b, c, d, x, cs, ds)
                for i in range(n):
                    Tg[k, i] = x[i]
        for i in range(n):
            if is_mag[i]:
                Te_mid = 0.5 * (T[0, i] + Tg[0, i])
                Tp_mid = 0.5 * (T[1, i] + Tg[1, i])
                m[i] += dt * koopmans_dmdt(m[i], Te_mid, Tp_mid,
                                           R_cell[i], Tc_cell[i])
                if m[i] < 0.0:
                    m[i] = 0.0
                elif m[i] > 1.0:
                    m[i] = 1.0
        for k in range(K):
            for i in range(n):
                T[k, i] = Tg[k, i]
    return T, m
