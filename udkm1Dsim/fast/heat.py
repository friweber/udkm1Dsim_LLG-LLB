"""Finite-volume heat diffusion for K coupled subsystems, on a Numba kernel.

ONE STEPPER, NOT FOUR. `run_ntm` is the theta method: theta = 1 is backward
Euler, theta = 1/2 is Crank-Nicolson. The previous version of this file carried
six entry points -- forward Euler, backward Euler and Crank-Nicolson, each in a
single-temperature and a K-subsystem flavour, plus a seventh kernel for the
M3TM -- which were the same loop written out repeatedly so that a teaching
document could plot one against another. A single temperature is K = 1, and an
explicit scheme is not something a stiff two-temperature problem should be
offered, so both are gone. The archive (heat_backup.py) still has them.

WHY BOTH THETAS EXIST, AND WHAT THAT IS WORTH -- MEASURED. Crank-Nicolson is
A-stable but not L-stable: its amplification factor tends to -1 as |lambda| dt
grows, so the stiffest modes do not decay, they alternate sign. The numbers say
this problem has such modes -- for nickel at the step size the bridge picks
after the pulse (dt ~ 1.1e-14 s) the fastest electron-diffusion mode has
lambda = kappa_e/(C_e dz^2) ~ 6e15 /s, giving lambda dt ~ 100 and a CN
amplification of -0.96, against 0.009 for backward Euler.

So the march starts with two backward-Euler steps before switching to
Crank-Nicolson (Rannacher), and on THESE samples that turns out to buy nothing
measurable: it moves the answer by 1e-6 K, and inside a homogeneous layer only
0.7% of neighbouring second differences flip sign, where a live ringing mode
would flip nearly every one. The stiff modes are simply never excited, because
the absorption profile is smooth and the coefficients are frozen at the Picard
midpoint. The startup is kept anyway -- it costs two steps out of ~1e4 and the
stability argument is sound for a sharper pulse, a coarser step or a
discontinuous initial condition -- but it is insurance, not a fix for anything
observed here, and it should not be described as one.

MATERIAL PROPERTIES ARE TABLES, NOT RECOGNISED FORMS. Every heat capacity,
conductivity and coupling arrives as a packed table built in tables.py by
sampling the toolbox's own lambda -- so the kernel neither knows nor cares
whether a coupling is a pairwise exchange, Koopmans' rate equation, or
something nobody has written yet. This is what lets the M3TM run through this
one stepper instead of a kernel of its own: a magnetization is simply a
subsystem whose conductivity is zero and whose "coupling" is its rate equation,
which is exactly how the toolbox itself represents it.

THE COUPLING IS LINEARISED, NOT SPLIT. With a general f_k(T) there is no
gain/loss matrix to fold into the diagonal, so stability comes from the
derivative instead. Around the current Picard estimate Ts,

    f_k(T) ~ f_k(Ts) + d_k (T_k - Ts_k),        d_k = df_k/dT_k at Ts

and the d_k T_k term goes on the diagonal while the rest goes to the
right-hand side. For a relaxing coupling d_k < 0, so the diagonal grows and the
system stays diagonally dominant however stiff G/C becomes -- the same
unconditional stability the old gain/loss split gave, without needing to know
that the coupling was pairwise.

FACE CONDUCTIVITY IS NOT A SETTING. Two cells in series are two thermal
resistances in series, so the face value is the width-weighted harmonic mean of
the two node conductivities. That is the only rule here. udkm1Dsim's own
interior stencil instead takes kappa from the higher-index cell
(simulations/heat.py:1258-1265), which is not symmetric under flipping the
stack though the physics is; the harmonic mean reproduces the toolbox's own
Radau result to 0.2% of the temperature excursion on a real sample anyway, so
nothing is lost by not offering the alternative. The archive
(heat_backup.py) still carries it for the comparison.

"""

import numpy as np
from numba import njit

from .tables import prop_value

# Boundary conditions (ints, so they pass cleanly into njit).
INSULATED = 0   # zero-flux Neumann: the missing face flux is dropped
DIRICHLET = 1   # fixed temperature: identity row

# Property kinds, the first axis of the `pidx` lookup built by the bridge.
CAP, COND, CPL, DCPL = 0, 1, 2, 3

BE, CN = 1.0, 0.5   # the two thetas the bridge uses


# --------------------------------------------------------------------------- #
# Face conductivity
# --------------------------------------------------------------------------- #
@njit(fastmath=True)
def get_face_conductivity(k, dP, dE, out):
    """Width-weighted HARMONIC mean of the two neighbouring conductivities.

    Two cells in series are two thermal resistances in series, so the correct
    face value is the harmonic, not arithmetic, mean weighted by the
    node-to-face distances:  k_face = (dP + dE) / (dP/k_left + dE/k_right).
    It vanishes when either side does, so heat cannot cross an insulating
    boundary -- an arithmetic mean would leak a spurious flux there.
    """
    for i in range(len(k) - 1):
        kl, kr = k[i], k[i + 1]
        if kl <= 0.0 or kr <= 0.0:
            out[i] = 0.0
        else:
            out[i] = (dP[i] + dE[i]) / (dP[i] / kl + dE[i] / kr)
    return out


@njit(inline='always', fastmath=True)
def gaussian_pulse(t, t0, sig):
    """Dimensionless time profile; the area normalisation lives in S(z)."""
    return np.exp(-0.5 * ((t - t0) / sig) ** 2)


# --------------------------------------------------------------------------- #
# Linear algebra
# --------------------------------------------------------------------------- #
@njit(fastmath=True)
def thomas_solve(a, b, c, d, x, cs, ds):
    """In-place tridiagonal solve of a x = d.

    a (sub, n-1), b (diag, n), c (super, n-1), d (rhs, n); result in x.
    cs, ds are scratch buffers, passed in so a per-step call allocates nothing.
    """
    n = len(d)
    if n == 1:
        x[0] = d[0] / b[0]
        return
    cs[0] = c[0] / b[0]
    ds[0] = d[0] / b[0]
    for i in range(1, n - 1):
        m = b[i] - a[i - 1] * cs[i - 1]
        cs[i] = c[i] / m
        ds[i] = (d[i] - a[i - 1] * ds[i - 1]) / m
    ds[n - 1] = (d[n - 1] - a[n - 2] * ds[n - 2]) / (b[n - 1]
                                                     - a[n - 2] * cs[n - 2])
    x[n - 1] = ds[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = ds[i] - cs[i] * x[i + 1]


# --------------------------------------------------------------------------- #
# One step, in four named pieces
#
# Each equation below lives in exactly one place, small enough to read whole.
# They are separate functions rather than comments inside one long loop so that
# the physics (what a coefficient IS) is separable from the bookkeeping (which
# buffer it goes in), but nothing is hidden behind them: every line of algebra
# that decides a number is still written out here in full.
# --------------------------------------------------------------------------- #
@njit(inline='always', fastmath=True)
def _column(T, i, K, out):
    """The K-vector of subsystem values at cell i -- what a property reads."""
    for k in range(K):
        out[k] = T[k, i]
    return out


@njit(inline='always', fastmath=True)
def _cell_properties(k, Ts, mat, pidx, props, terms, facs, data, rho,
                     C, kap, fk, dfk, col):
    """Per-cell coefficients of subsystem k, frozen at the Picard midpoint Ts.

        C   = rho * c_k(T)          volumetric heat capacity
        kap = kappa_k(T)            conductivity, before the face average
        fk  = f_k(T)                the coupling right-hand side
        dfk = df_k/dT_k             its derivative, for the implicit diagonal

    All four come from the same packed tables, so a coupling that happens to be
    a rate equation is read exactly like one that happens to be an exchange.
    """
    K, n = Ts.shape
    for i in range(n):
        _column(Ts, i, K, col)
        m = mat[i]
        C[i] = rho[i] * prop_value(pidx[CAP, m, k], col, props, terms, facs, data)
        kap[i] = prop_value(pidx[COND, m, k], col, props, terms, facs, data)
        fk[i] = prop_value(pidx[CPL, m, k], col, props, terms, facs, data)
        dfk[i] = prop_value(pidx[DCPL, m, k], col, props, terms, facs, data)


@njit(inline='always', fastmath=True)
def _conductances(i, n, theta, dt, kface, hf, dz, C_i):
    """The two face conductances of cell i, already weighted by theta.

        g = theta * dt * k_face / (h_face * dz * C)

    Dimensionless: the fraction of cell i's heat content that crosses a face in
    one step. A missing face at either end contributes nothing, which is the
    insulated boundary.
    """
    ge = theta * dt * kface[i] / (hf[i] * dz * C_i) if i < n - 1 else 0.0
    gw = theta * dt * kface[i - 1] / (hf[i - 1] * dz * C_i) if i > 0 else 0.0
    return ge, gw


@njit(inline='always', fastmath=True)
def _assemble(theta, k, T, Ts, C, kface, fk, dfk, f_old, dz, hf, dt,
              S_amp, gt, bc_left, bc_right, val_left, val_right, a, b, c, d):
    """Build subsystem k's tridiagonal system for one step.

    Row i is the theta method applied to

        C dT/dt = d/dz(kappa dT/dz) + S delta_k0 + f_k(T),

    with the coupling linearised about the Picard midpoint,

        f_k(T) ~ f_k(Ts) + dfk (T_k - Ts_k),

    so the dfk*T_k part can go on the diagonal. dfk < 0 for a relaxing
    coupling, so `- theta dt dfk / C` ADDS to the diagonal and the system stays
    diagonally dominant no matter how stiff the coupling is. That is where
    unconditional stability comes from now that there is no gain/loss matrix.
    """
    n = len(d)
    for i in range(n):
        ge, gw = _conductances(i, n, theta, dt, kface, hf, dz[i], C[i])
        # implicit half: fluxes at the new level, plus the linearised coupling
        b[i] = 1.0 + gw + ge - theta * dt * dfk[i] / C[i]
        if i < n - 1:
            c[i] = -ge
        if i > 0:
            a[i - 1] = -gw
        # explicit half: source, the part of f_k not on the diagonal, and --
        # for theta < 1 -- the old-level flux and coupling
        src = S_amp[i] * gt if k == 0 else 0.0
        # linearised about Ts, which is where fk and dfk were evaluated --
        # using T here instead would move the expansion point away from the
        # coefficients and quietly cost the scheme its second order
        cpl = fk[i] - dfk[i] * Ts[k, i]
        d[i] = T[k, i] + dt * (src + theta * cpl) / C[i]
        if theta < 1.0:
            d[i] += dt * (1.0 - theta) * f_old[k, i] / C[i]
            oe = (1.0 - theta) / theta
            if i < n - 1:
                d[i] += oe * ge * (T[k, i + 1] - T[k, i])
            if i > 0:
                d[i] += oe * gw * (T[k, i - 1] - T[k, i])
    if bc_left == DIRICHLET:
        b[0] = 1.0
        c[0] = 0.0
        d[0] = val_left
    if bc_right == DIRICHLET:
        b[n - 1] = 1.0
        a[n - 2] = 0.0
        d[n - 1] = val_right


@njit(inline='always', fastmath=True)
def _solve_column(conducts, a, b, c, d, x, cs, ds):
    """Solve one subsystem's system.

    A subsystem that conducts nowhere has a = c = 0, so its matrix is diagonal
    and the Thomas sweep would be arithmetic spent proving that. The
    magnetization column is the case that matters, but nothing here is specific
    to it.
    """
    if conducts:
        thomas_solve(a, b, c, d, x, cs, ds)
    else:
        for i in range(len(d)):
            x[i] = d[i] / b[i]


# --------------------------------------------------------------------------- #
# The stepper
# --------------------------------------------------------------------------- #
@njit(fastmath=True)
def _workspace(K, n):
    """Every scratch buffer one step needs, allocated once per call.

    They are passed down rather than allocated inside the loops because a
    Numba allocation is a real malloc: done per step, per Picard pass, per
    subsystem, it would dominate the runtime of a solver whose whole point is
    not to be slow.

        C, kap        per-cell heat capacity and conductivity of ONE subsystem
        kface         conductivity on the n-1 faces between cells
        fk, dfk       the coupling and its derivative wrt the own temperature
        f_old         the coupling at the old level, all K subsystems
        a, b, c, d    sub-, main-, super-diagonal and right-hand side
        x             the solution of one tridiagonal system
        cs, ds        Thomas sweep scratch
        Tg            the Picard estimate of the new profile
        Ts            the midpoint 0.5*(T + Tg) the coefficients are frozen at
        col           the K-vector of one cell, what a property table reads
    """
    return (np.empty(n), np.empty(n), np.empty(n - 1),
            np.empty(n), np.empty(n), np.empty((K, n)),
            np.empty(n - 1), np.empty(n), np.empty(n - 1), np.empty(n),
            np.empty(n), np.empty(n - 1), np.empty(n),
            np.empty((K, n)), np.empty((K, n)), np.empty(K))


@njit(fastmath=True)
def run_ntm(theta, T, steps, dt, t_start, dz, hf, dP, dE, rho, mat,
            pidx, props, terms, facs, data, S_amp, t0, sig,
            bc_left, bc_right, val_left, val_right, n_picard, diffuses):
    """Advance K coupled subsystems by `steps` steps of size `dt`, in place.

        C_k dT_k/dt = d/dz(kappa_k dT_k/dz) + S delta_k0 + f_k(T)

    T is (K, n). theta = 1 is backward Euler, theta = 1/2 Crank-Nicolson.

    Each step: freeze the temperature-dependent coefficients at the Picard
    midpoint of the current estimate of the new profile (the old profile on the
    first pass), assemble one tridiagonal system per subsystem, solve, repeat.
    The subsystems are coupled only through those frozen coefficients, which is
    what lets them be solved one at a time.

    pidx is (4, n_mat, K): the property index for CAP / COND / CPL / DCPL of
    each material and subsystem, into the packed tables (props, terms, facs, data).
    """
    K, n = T.shape
    (C, kap, kface, fk, dfk, f_old,
     a, b, c, d, x, cs, ds, Tg, Ts, col) = _workspace(K, n)

    for s in range(steps):
        # Backward Euler evaluates the source at the new level, Crank-Nicolson
        # at the midpoint; each is consistent with its own flux weighting.
        t_src = (t_start + (s + 1.0) * dt if theta >= 1.0
                 else t_start + (s + 0.5) * dt)
        gt = gaussian_pulse(t_src, t0, sig)

        # The explicit half of the coupling is evaluated once per step, at the
        # OLD level -- it does not move during the Picard iteration.
        if theta < 1.0:
            for i in range(n):
                _column(T, i, K, col)
                for k in range(K):
                    f_old[k, i] = prop_value(pidx[CPL, mat[i], k], col,
                                             props, terms, facs, data)

        for k in range(K):
            for i in range(n):
                Tg[k, i] = T[k, i]

        for _ in range(n_picard):
            for k in range(K):
                for i in range(n):
                    Ts[k, i] = 0.5 * (T[k, i] + Tg[k, i])
            for k in range(K):
                _cell_properties(k, Ts, mat, pidx, props, terms, facs, data, rho,
                                 C, kap, fk, dfk, col)
                get_face_conductivity(kap, dP, dE, kface)
                _assemble(theta, k, T, Ts, C, kface, fk, dfk, f_old, dz, hf, dt,
                          S_amp, gt, bc_left, bc_right, val_left, val_right,
                          a, b, c, d)
                _solve_column(diffuses[k], a, b, c, d, x, cs, ds)
                for i in range(n):
                    Tg[k, i] = x[i]

        for k in range(K):
            for i in range(n):
                T[k, i] = Tg[k, i]
    return T


# --------------------------------------------------------------------------- #
# Geometry
# --------------------------------------------------------------------------- #
def midpoint_grid(d_mid, thickness):
    """Finite-volume geometry for a non-uniform cell-midpoint grid.

    d_mid: cell-centre positions (n); thickness: control volumes (n). Faces sit
    between midpoints, so hf[i] = d_mid[i+1] - d_mid[i] and the node-to-face
    half-distances are half the respective cell thicknesses.
    """
    dz = np.asarray(thickness, dtype=float)
    hf = np.diff(np.asarray(d_mid, dtype=float))
    dP = dz[:-1] / 2.0
    dE = dz[1:] / 2.0
    return dz, hf, dP, dE
