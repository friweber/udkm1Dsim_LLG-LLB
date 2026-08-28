# Numba kernels for magnetization dynamics: LLG with a Koopmans longitudinal
# term, and the LLB longitudinal/transverse split.
#
# WHAT THE TWO EQUATIONS DO DIFFERENTLY, IN ONE LINE EACH.
#
#   LLG   dm/dt = -gamma m x H  -  gamma alpha m x (m x H)          |m| CONSERVED
#   LLB   the same, plus a LONGITUDINAL term that relaxes |m| toward
#         the mean-field equilibrium m_e(T)                          |m| VARIES
#
# That is the whole conceptual difference, and it is why a demagnetization
# experiment cannot be described by bare LLG: LLG can tip a spin over, but it
# cannot shrink it. Everything else -- anisotropy, exchange, magnetoelastic
# coupling -- enters both through the same effective field H.
#
# To describe demagnetization with LLG anyway, one bolts a longitudinal rate
# onto it. The usual choice is Koopmans' M3TM,
#
#   dm/dt|_long = R m (T_p/T_C) [1 - m coth(m T_C/T_e)],
#
# which is a rate equation derived from phonon-mediated Elliott-Yafet spin
# flips rather than from the mean-field free energy LLB uses. So "LLG + M3TM"
# and "LLB" reach the same observable by genuinely different routes, and
# comparing them on one sample is the point of Section 9.
#
# WHY EXPLICIT RK4 RATHER THAN AN IMPLICIT SOLVER. Precession is oscillatory,
# not stiff: the fastest time scale is 1/(gamma |H_eff|), a real physical
# frequency, and resolving it is the physics rather than an artefact of the
# discretisation. `max_step` below turns that statement into a number the
# caller can check.

import numpy as np
from numba import njit
from scipy.optimize import brentq
from scipy.constants import k as K_B

# electron gyromagnetic ratio [rad/(s T)], the value udkm1Dsim's LLG uses --
# now the DEFAULT a per-(site, sublattice) `gamma` array is filled with, not a
# constant the kernel itself uses. Fe and Gd have measurably different
# gyromagnetic ratios, which matters once a site can hold more than one
# sublattice (Stage 1 onward); a single-sublattice caller fills `gamma` with
# this value everywhere and gets today's behaviour back exactly.
GAMMA_E = -1.761e11


@njit(fastmath=True, cache=True)
def koopmans_dmdt(m, T_e, T_p, R, Tc):
    """Koopmans' M3TM longitudinal rate, per layer.

    dm/dt = R m (T_p/Tc) [1 - m coth(m Tc/T_e)]

    THE LIMIT AT m -> 0 IS 0/0 and has to be taken analytically: coth(x) -> 1/x
    gives a bracket of 1 - T_e/Tc, which is finite and negative above Tc. The
    toolbox instead clamps the tanh denominator to machine epsilon, which sends
    the bracket to -inf and inflates the rate exactly where a fully demagnetised
    layer sits. A 100 fs pulse drives m through zero, so this matters.
    """
    if T_e <= 0.0 or Tc <= 0.0:
        return 0.0
    x = m * Tc / T_e
    if abs(x) < 1e-8:
        bracket = 1.0 - T_e / Tc
    else:
        bracket = 1.0 - m / np.tanh(x)
    return R * m * (T_p / Tc) * bracket


@njit(fastmath=True, cache=True)
def _kind_aniso_field(mx, my, mz, ms, kind, K1, K2):
    """Hexagonal (kind==1) or cubic (kind==2) anisotropy field, on top of the
    existing kind==0 (per-axis, free-exponent) term above -- a genuinely
    different parametrisation, not a replacement for it.

    Both energies are written in terms of the UNIT vector n = m/|m| (the
    standard convention: anisotropy depends on direction only, not on how far
    `m` has demagnetized) rather than `m` directly, unlike the kind==0 term.
    Differentiating a function of n = m/|m| against m uses one general
    identity for any such energy:

        dE/dm_c = (1/r) [ dE/dn_c - n_c (n . dE/dn) ]     (r = |m|)

    i.e. take the gradient against the unit vector, then project it onto the
    plane tangent to n and scale by 1/r -- derived once here, reused for both
    symmetries below instead of re-deriving the m-dependence per case.

    Hexagonal/uniaxial: E = K1(1-nz^2) + K2(1-nz^2)^2, so dE/dn is nonzero
    only along z: dE/dnz = -2 nz [K1 + 2 K2 (1-nz^2)].

    Cubic (Callen-Callen): E = K1(nx^2ny^2+ny^2nz^2+nz^2nx^2) + K2 nx^2ny^2nz^2,
    dE/dnx = 2 nx [K1(ny^2+nz^2) + K2 ny^2 nz^2], and its two cyclic partners.

    Returns the FIELD contribution (already H = -(1/ms) dE/dm), validated
    against a numerical gradient of the same energies in
    `validate_stage2_aniso.py` rather than trusted from this derivation alone.
    """
    if kind == 0 or ms <= 0.0:
        return 0.0, 0.0, 0.0
    r = np.sqrt(mx * mx + my * my + mz * mz)
    if r <= 0.0:
        return 0.0, 0.0, 0.0
    nx, ny, nz = mx / r, my / r, mz / r
    if kind == 1:
        gnx, gny, gnz = 0.0, 0.0, -2.0 * nz * (K1 + 2.0 * K2 * (1.0 - nz * nz))
    else:
        gnx = 2.0 * nx * (K1 * (ny * ny + nz * nz) + K2 * ny * ny * nz * nz)
        gny = 2.0 * ny * (K1 * (nx * nx + nz * nz) + K2 * nx * nx * nz * nz)
        gnz = 2.0 * nz * (K1 * (nx * nx + ny * ny) + K2 * nx * nx * ny * ny)
    n_dot_g = nx * gnx + ny * gny + nz * gnz
    dEdmx = (gnx - nx * n_dot_g) / r
    dEdmy = (gny - ny * n_dot_g) / r
    dEdmz = (gnz - nz * n_dot_g) / r
    return -dEdmx / ms, -dEdmy / ms, -dEdmz / ms


@njit(fastmath=True, cache=True)
def _magnetoelastic_field(mx, my, mz, ms, B1, eta_zz, me_q):
    """Magnetoelastic field from the ONE strain component the (1D) phonon
    solver actually produces, eta_zz.

    E_me = B1 eta_zz (me_q (mx^2+my^2) + mz^2)   =>   H_me = -(1/ms) dE_me/dm

    `me_q` is the assumed ratio eta_xx = eta_yy = me_q * eta_zz -- an
    EXPLICIT, named stand-in for the in-plane strain this solver does not
    compute, not a silent assumption. `me_q = 0` (the default) is the fully
    clamped-to-substrate picture, which is already implicitly what a 1D
    strain solver assumes by only producing eta_zz in the first place;
    `me_q = -nu/(1-nu)` is the Poisson-ratio biaxial alternative if wanted.

    Written directly in terms of `m` (not the unit vector n = m/|m| that the
    NEW kind==1/2 anisotropy terms use), the same convention the ORIGINAL
    kind==0 uniaxial term already uses. Deliberately, not by accident: at
    me_q=0 this is then bit-identical to that kind==0 term with a single
    z-axis coefficient K = B1*eta_zz (checked directly, not assumed -- an
    earlier draft of this docstring claimed the match was against the NEW
    hexagonal (kind==1) term instead, which uses normalized n and differs by
    up to a few percent; the two conventions are not interchangeable). Cubic
    and hexagonal magnetoelastic coupling do not need separate code here the
    way anisotropy does, because only eta_zz exists; shear terms (B2,
    off-diagonal strain) have no data behind them with a 1D solver and are
    out of scope.
    """
    if B1 == 0.0 or eta_zz == 0.0 or ms <= 0.0:
        return 0.0, 0.0, 0.0
    coeff = -2.0 * B1 * eta_zz / ms
    return coeff * me_q * mx, coeff * me_q * my, coeff * mz


@njit(fastmath=True, cache=True)
def _effective_field(m, H_ext, aniso, aniso_exp, aniso_kind, aniso_coeff,
                     m_sat, A_exch, thickness, J_inter, me_coeff, me_q,
                     eta_zz, H_eff):
    """H_eff = H_ext + uniaxial anisotropy + interlayer exchange + intra-cell
    (inter-sublattice) exchange, per site and per sublattice.

    `m` is (N, S, 3): N spatial sites (depth layers), S sublattices per site
    (S=1 for an ordinary ferromagnet, S=2 for a ferrimagnet).

    Exchange couples a layer only to its two neighbours WITHIN THE SAME
    SUBLATTICE -- the chain runs in the depth direction, so this is the
    discrete Laplacian of m weighted by the exchange stiffness, taken
    separately for each sublattice's own chain. Setting A_exch = 0 decouples
    the layers, which is what "LLG with uncoupled spins" means.

    `J_inter` is a DIFFERENT physical object from `A_exch`, deliberately kept
    as a separate term rather than folded into the same array: it is a
    same-site Weiss/molecular-field coupling between the two sublattices of
    one ferrimagnetic unit cell, not a discretized spatial gradient, so it
    carries NO 1/d^2 factor. Its convention is J/m^3 (energy density), the
    same convention `aniso` already uses -- NOT `exch_stiffness`'s J/m, which
    only makes sense divided by a distance squared. Confusing the two would
    silently produce a field wrong by roughly (lattice spacing)^-2. Negative
    `J_inter` favours antiparallel alignment (the GdFeCo-type ferrimagnetic
    case); only read when S==2.

    `J_inter` IS PER-SUBLATTICE, (N, S), NOT ONE SCALAR PER SITE. The field
    sublattice a feels from its partner b is (2 J_inter[i,a]/m_sat[i,a]) m_b,
    and matching that to the mean-field Weiss field k_B J0_AB m_b / mu_at[i,a]
    gives J_inter[i,a] = m_sat[i,a] k_B J0_AB / (2 mu_at[i,a]) -- which
    depends on a through m_sat/mu_at, i.e. through the sublattice's atomic
    NUMBER DENSITY. Those densities differ in any real ferrimagnet (checked
    for GdFeCo-like moments, Fe 2.2 mu_B against Gd 7.6 mu_B: the two
    required values differ by a factor 4.8), so a single shared scalar would
    silently mis-scale one of the two sublattices' coupling.
    """
    n = m.shape[0]
    n_sub = m.shape[1]
    for i in range(n):
        for a in range(n_sub):
            ms = m_sat[i, a]
            for c in range(3):
                H_eff[i, a, c] = H_ext[c]
            if ms <= 0.0:
                continue
            # uniaxial anisotropy along each cartesian axis, exponent as in LL
            for c in range(3):
                if aniso[i, a, c] != 0.0:
                    H_eff[i, a, c] -= (2.0 * aniso[i, a, c] / ms) * m[i, a, c] * \
                        (abs(m[i, a, c]) ** max(aniso_exp[i, a] - 1.0, 0.0))
            # Hexagonal or cubic anisotropy, ADDED on top of the kind==0 term
            # above rather than replacing it -- the two are independent knobs.
            hax, hay, haz = _kind_aniso_field(
                m[i, a, 0], m[i, a, 1], m[i, a, 2], ms,
                aniso_kind[i, a], aniso_coeff[i, a, 0], aniso_coeff[i, a, 1])
            H_eff[i, a, 0] += hax
            H_eff[i, a, 1] += hay
            H_eff[i, a, 2] += haz
            hmx, hmy, hmz = _magnetoelastic_field(
                m[i, a, 0], m[i, a, 1], m[i, a, 2], ms,
                me_coeff[i, a], eta_zz[i], me_q[i, a])
            H_eff[i, a, 0] += hmx
            H_eff[i, a, 1] += hmy
            H_eff[i, a, 2] += hmz
            # Nearest-neighbour exchange. A_exch is (N, S, 2): the stiffness
            # toward the layer above and toward the layer below, which the
            # toolbox keeps separate because they differ at an interface
            # between two materials.
            if thickness[i] > 0.0:
                d2 = thickness[i] * thickness[i]
                for c in range(3):
                    lap = 0.0
                    if i > 0 and A_exch[i, a, 0] > 0.0:
                        lap += 2.0 * A_exch[i, a, 0] / (ms * d2) * \
                            (m[i - 1, a, c] - m[i, a, c])
                    if i < n - 1 and A_exch[i, a, 1] > 0.0:
                        lap += 2.0 * A_exch[i, a, 1] / (ms * d2) * \
                            (m[i + 1, a, c] - m[i, a, c])
                    H_eff[i, a, c] += lap
            # Intra-cell exchange with the OTHER sublattice at the same site.
            # PLUS, same sign convention as the Laplacian term above: positive
            # coupling aligns with the partner, negative anti-aligns. Checked
            # empirically, not just derived -- a MINUS here (tried first)
            # relaxed two canted spins to PARALLEL under antiferromagnetic
            # J_inter, the opposite of the intended physics.
            if n_sub == 2 and J_inter[i, a] != 0.0:
                b = 1 - a
                for c in range(3):
                    H_eff[i, a, c] += (2.0 * J_inter[i, a] / ms) * m[i, b, c]


@njit(fastmath=True, cache=True)
def _cross_products(mx, my, mz, hx, hy, hz):
    """m x H and m x (m x H) -- the two cross products every one of these
    equations builds its transverse dynamics from. This is the ONLY place
    they are computed, so `llg_rhs` and `llb_rhs` cannot silently diverge on
    THIS part.

    Deliberately NOT the whole transverse dm/dt: `llg_rhs` (matching
    upstream udkm1Dsim's own LLG) scales the whole thing by gamma*|m|, while
    `llb_rhs` (matching upstream `LLB`, `simulations/magnetization.py:751`)
    does not, and additionally divides its damping terms by |m|^2 rather
    than clamping |m| to 1 -- two genuinely different conventions, checked
    directly against upstream rather than assumed to match, so forcing one
    shared "transverse dm/dt" helper across both would hide a real
    difference rather than remove duplication.
    """
    px = my * hz - mz * hy
    py = mz * hx - mx * hz
    pz = mx * hy - my * hx
    dx = my * pz - mz * py
    dy = mz * px - mx * pz
    dz = mx * py - my * px
    return px, py, pz, dx, dy, dz


@njit(fastmath=True, cache=True)
def llg_rhs(m, T_e, T_p, H_ext, gamma, alpha, R, Tc, aniso, aniso_exp,
            aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
            me_coeff, me_q, eta_zz, H_eff, out):
    """dm/dt for LLG plus the Koopmans longitudinal term, per site and
    sublattice.

        dm/dt = gamma |m| (m x H + alpha m x (m x H)) + m dm/dt|_long

    The transverse part is written exactly as udkm1Dsim's LLG writes it, so
    the two can be diffed term by term. The longitudinal part multiplies m
    itself, which is what lets |m| change -- in bare LLG that term is absent
    and |m| is conserved to integration error. `T_e, T_p, alpha, R, Tc` are
    now (N, S): the M3TM rate is independent per sublattice, coupled to the
    other sublattice only through the exchange field entering `H_eff`, not
    through this rate itself.

    KNOWN LIMITATION OF THIS TWO-SUBLATTICE M3TM -- A DOCUMENTED
    SIMPLIFICATION, NOT AN OVERSIGHT. Because `koopmans_dmdt` sees only
    `mag = |m_i|`, and the exchange field can only ROTATE `m` (both transverse
    terms are cross products with it), the inter-sublattice coupling has
    EXACTLY ZERO effect on either sublattice's demagnetization MAGNITUDE --
    verified directly, turning `J_inter` on changes |m_A| and |m_B| by 0.0e+00.
    It enforces "stay antiparallel while each decays independently", not any
    drag between the two decay curves.

    The literature two-sublattice M3TM (Beens, Duine and Koopmans, Phys. Rev.
    B 100, 220409(R) (2019)) instead couples the RATES themselves, via an
    inter-sublattice electron-mediated spin-flip term roughly
    dm_A/dt|_long = R_AA(...) + R_AB(m_B, ...). That cross term is what
    produces the sublattice drag and transient ferromagnetic-like state
    central to all-optical switching in GdFeCo, and this model structurally
    cannot reproduce it. Adding it needs a new material parameter (R_AB) that
    is not currently asked for; it would be an isolated addition at this call
    site, not a redesign.
    """
    n = m.shape[0]
    n_sub = m.shape[1]
    _effective_field(m, H_ext, aniso, aniso_exp, aniso_kind, aniso_coeff,
                     m_sat, A_exch, thickness, J_inter, me_coeff, me_q,
                     eta_zz, H_eff)
    for i in range(n):
        for a in range(n_sub):
            mx, my, mz = m[i, a, 0], m[i, a, 1], m[i, a, 2]
            hx, hy, hz = H_eff[i, a, 0], H_eff[i, a, 1], H_eff[i, a, 2]
            mag = np.sqrt(mx * mx + my * my + mz * mz)
            if mag > 1.0:
                mag = 1.0
            px, py, pz, dx, dy, dz = _cross_products(mx, my, mz, hx, hy, hz)
            gm = gamma[i, a] * mag
            out[i, a, 0] = gm * (px + alpha[i, a] * dx)
            out[i, a, 1] = gm * (py + alpha[i, a] * dy)
            out[i, a, 2] = gm * (pz + alpha[i, a] * dz)
            if R[i, a] > 0.0:
                rate = koopmans_dmdt(mag, T_e[i, a], T_p[i, a], R[i, a], Tc[i, a])
                out[i, a, 0] += mx * rate
                out[i, a, 1] += my * rate
                out[i, a, 2] += mz * rate


@njit(fastmath=True, cache=True)
def run_llg(m, steps, dt, t_start, delays, temp_e, temp_p, H_ext, gamma,
            alpha, R, Tc, aniso, aniso_exp, aniso_kind, aniso_coeff, m_sat,
            A_exch, thickness, J_inter, me_coeff, me_q, eta_zz_table):
    """Advance `m` (N, S, 3) by `steps` RK4 steps, in place.

    The temperature (and strain) at time t is taken from the largest delay
    <= t, the same piecewise-constant convention udkm1Dsim's finderb lookup
    uses, so both routes see an identical drive. `temp_e`/`temp_p` are
    (n_delays, N, S); `eta_zz_table` is (n_delays, N) -- one strain per
    spatial site, shared by every sublattice living there, since strain is a
    property of the lattice, not of a particular sublattice's spins.
    """
    n = m.shape[0]
    n_sub = m.shape[1]
    H_eff = np.zeros((n, n_sub, 3))
    k1 = np.zeros((n, n_sub, 3))
    k2 = np.zeros((n, n_sub, 3))
    k3 = np.zeros((n, n_sub, 3))
    k4 = np.zeros((n, n_sub, 3))
    tmp = np.zeros((n, n_sub, 3))
    n_delays = len(delays)

    t = t_start
    for _ in range(steps):
        idx = 0
        while idx < n_delays - 1 and delays[idx + 1] <= t:
            idx += 1
        Te = temp_e[idx]
        Tp = temp_p[idx]
        eta_zz = eta_zz_table[idx]

        llg_rhs(m, Te, Tp, H_ext, gamma, alpha, R, Tc, aniso, aniso_exp,
                aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
                me_coeff, me_q, eta_zz, H_eff, k1)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k1[i, a, c]
        llg_rhs(tmp, Te, Tp, H_ext, gamma, alpha, R, Tc, aniso, aniso_exp,
                aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
                me_coeff, me_q, eta_zz, H_eff, k2)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k2[i, a, c]
        llg_rhs(tmp, Te, Tp, H_ext, gamma, alpha, R, Tc, aniso, aniso_exp,
                aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
                me_coeff, me_q, eta_zz, H_eff, k3)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + dt * k3[i, a, c]
        llg_rhs(tmp, Te, Tp, H_ext, gamma, alpha, R, Tc, aniso, aniso_exp,
                aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
                me_coeff, me_q, eta_zz, H_eff, k4)

        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    m[i, a, c] += (dt / 6.0) * (k1[i, a, c] + 2.0 * k2[i, a, c]
                                                + 2.0 * k3[i, a, c] + k4[i, a, c])
        t += dt
    return m


def max_step_longitudinal(R, Tc, temp_e, temp_p, safety=0.05):
    """Largest RK4 step the LONGITUDINAL relaxation will tolerate.

    THERE ARE TWO TIME SCALES AND THE SLOW ONE IS NOT THE BINDING ONE. The
    precession bound from `max_step` sees only gamma|H_eff|; the M3TM rate is
    an entirely separate, usually much faster clock, and a step chosen from the
    precession alone silently integrates it wrong. On 20 nm Ni at 1.5 mJ/cm^2
    the precession bound gives 2305 fs and the magnetization ends at 1.085 of
    its initial value -- above where it started, which the M3TM cannot do.
    Bounding by both gives 38 fs and 0.958, matching the analytic equilibrium.

    The rate is R m (T_p/T_C)[1 - m coth(m T_C/T_e)]. Its prefactor is bounded
    by R T_p/T_C, and the bracket by max(1, T_e/T_C) -- at m -> 0 the bracket
    tends to 1 - T_e/T_C, at m -> 1 it is small. Both are over-estimates, so
    the step can only come out too small.
    """
    R = np.asarray(R, dtype=float).reshape(-1)
    Tc = np.asarray(Tc, dtype=float).reshape(-1)
    live = (R > 0) & (Tc > 0)
    if not np.any(live):
        return np.inf
    Tp_max = float(np.max(temp_p))
    Te_max = float(np.max(temp_e))
    rate = np.max(R[live] / Tc[live]) * Tp_max * max(1.0, Te_max / np.min(Tc[live]))
    if rate <= 0.0:
        return np.inf
    return safety * 2.8 / rate


def max_step(H_ext, aniso, m_sat, A_exch, thickness, safety=0.05, gamma=None,
             J_inter=None, aniso_coeff=None):
    """Largest RK4 step the precession will tolerate, times a safety factor.

    The fastest mode is precession about the largest effective field,
    omega = |gamma| |H_eff|, and RK4 is stable to about 2.8/omega. Bounding
    |H_eff| by the sum of its parts -- external, anisotropy, exchange -- is
    the same Gershgorin-style argument the acoustic solver uses: it can only
    over-estimate the field, so the step can only come out too small.

    Exchange dominates when it is on: 2A/(M_s d^2) grows as the layers get
    thin, which is what makes coupled LLB stiffer than uncoupled LLG.

    `m_sat`/`aniso`/`A_exch` are now (N, S, ...) -- accepted with any leading
    shape and flattened here, since this is a plain Python function, not a
    kernel that needs a fixed ndim. `gamma` (N, S), defaulting to `GAMMA_E`
    everywhere: the bound uses the LARGEST |gamma| across sites, which can
    only over-estimate omega for any site with a smaller one, same spirit as
    bounding the field by the sum of its parts.

    `J_inter` (N,), the intra-cell (inter-sublattice) coupling: unlike
    `A_exch` it carries no distance factor at all (it is already a field
    strength, not a stiffness needing 1/d^2), so it is simply added to the
    field bound directly.

    `aniso_coeff` (N, S, 2): hexagonal or cubic anisotropy coefficients
    (zero at any site using kind==0, so it contributes nothing there).
    Bounded by 4(|K1|+2|K2|)/m_sat for both symmetries -- a loose but valid
    over-estimate (the true |dE/dn| peaks well below that for either
    symmetry; over-estimating only makes the step smaller, never wrong).
    """
    m_sat = np.asarray(m_sat, dtype=float)
    n_sub = m_sat.shape[-1] if m_sat.ndim > 1 else 1
    m_sat = m_sat.reshape(-1)
    good = m_sat > 0
    if not np.any(good):
        return np.inf
    if gamma is None:
        gamma = GAMMA_E
    gamma = np.asarray(gamma, dtype=float).reshape(-1)
    if gamma.size == 1:
        gamma = np.full(m_sat.shape, gamma.item())
    H = np.linalg.norm(np.asarray(H_ext, dtype=float))
    H += np.max(2.0 * np.abs(np.asarray(aniso, dtype=float).reshape(-1, 3)[good]).sum(axis=1)
                / m_sat[good])
    A = np.asarray(A_exch, dtype=float).reshape(-1, 2)[good].max(axis=1)
    d = np.repeat(np.asarray(thickness, dtype=float), n_sub)[good]
    with np.errstate(divide='ignore', invalid='ignore'):
        h_ex = np.where(d > 0, 4.0 * A / (m_sat[good] * d * d), 0.0)
    H += np.max(np.nan_to_num(h_ex))
    if J_inter is not None and n_sub == 2:
        J_inter = np.asarray(J_inter, dtype=float)
        H += np.max(np.abs(J_inter)) / np.min(m_sat[good])
    if aniso_coeff is not None:
        coeff = np.asarray(aniso_coeff, dtype=float).reshape(-1, 2)[good]
        H += np.max(4.0 * (np.abs(coeff[:, 0]) + 2.0 * np.abs(coeff[:, 1]))
                    / m_sat[good])
    if H <= 0.0:
        return np.inf
    return safety * 2.8 / (np.max(np.abs(gamma[good])) * H)


# ---------------------------------------------------------------------------
# LLB: mean-field longitudinal relaxation, single sublattice (Stage 4).
# ---------------------------------------------------------------------------
#
# UNIVERSAL, REDUCED-TEMPERATURE TABLE, NOT ONE PER MATERIAL. The S=1/2
# self-consistent equation m_e = tanh(T_C m_e / T) depends on T and T_C only
# through the ratio t = T/T_C -- so m_e(t) is the SAME function for every
# material, and one table built once at import time (in t, not in absolute
# T) serves every layer regardless of its own T_C, rather than needing a
# per-material table (awkward for a fixed-shape njit array) or rebuilding
# one per layer. `code/sec9_spindynamics/mean_field_llb.py` built this in
# absolute T for a single material (Ni); this is that same derivation
# (identical brentq solve, identical s = sqrt(1-t) grid for the same
# curvature reason near t=1) re-expressed in the dimensionless ratio so it
# generalises to a multilayer stack of different materials for free.

def _me_equation_reduced(m, t):
    return m - np.tanh(m / t)


def _build_me_table_reduced(n=600, t_min=0.08):
    """m_e(t) on a grid uniform in s = sqrt(1-t), t = T/T_C -- see
    `mean_field_llb._build_me_table_s12` for why a uniform-in-t grid
    undersamples the sharp curvature near t=1, and why tanh's saturation
    (bit-identical to 1.0 past argument ~19) forces t_min > 0 rather than
    t_min = 0. t_min=0.08 keeps 1/t_min ~ 12.5, comfortably below that
    saturation -- checked directly: t_min=0.05 (1/t_min=20) already fails
    brentq's sign-change bracket, the same failure mode
    `mean_field_llb._build_me_table_s12` documents at T_min=1K for Ni. No
    layer in this project runs colder than ~T_C/10, so nothing physical is
    lost.
    """
    s_max = np.sqrt(1.0 - t_min)
    s_grid = np.linspace(0.0, s_max, n)
    t_grid = 1.0 - s_grid**2
    me_grid = np.empty(n)
    me_grid[0] = 0.0
    for i in range(1, n):
        me_grid[i] = brentq(_me_equation_reduced, 1e-12, 1.0 - 1e-12,
                            args=(t_grid[i],), xtol=1e-13)
    return t_grid[::-1].copy(), me_grid[::-1].copy()


T_REDUCED_TABLE, ME_REDUCED_TABLE = _build_me_table_reduced()

# The SAME table stored as m_e^2, which is what every formula below actually
# consumes (all of them use m_e only via m_e^2). This is not a convenience
# duplicate -- interpolating m_e^2 is CORRECT near t=1 where interpolating
# m_e is not. m_e ~ sqrt(3(1-t)) has a square-root CUSP at the critical
# point, so a straight line between grid points systematically UNDERSHOOTS
# it; m_e^2 ~ 3(1-t) is LINEAR there, so the same linear interpolation is
# essentially exact.
#
# That distinction is load-bearing, not cosmetic. chi_par's denominator is
# (t - 1 + m_e^2), which is ~2(1-t) > 0 with the true m_e but goes NEGATIVE
# once the interpolated m_e^2 falls below (1-t) -- checked directly, that
# happens within ~1e-7 of t=1 and yields an unphysical NEGATIVE
# susceptibility (chi = -1.1e7 at 1-t = 1e-7), i.e. a longitudinal term that
# pushes |m| AWAY from equilibrium instead of toward it, exactly where a
# demagnetization run crossing T_C spends its most delicate steps.
ME2_REDUCED_TABLE = ME_REDUCED_TABLE ** 2


@njit(fastmath=True, cache=True)
def m_e_reduced_lookup(t, t_table, me_table):
    return np.interp(t, t_table, me_table)


@njit(fastmath=True, cache=True)
def m_e_sq_reduced_lookup(t, t_table, me2_table):
    """m_e(t)^2 by linear interpolation -- see ME2_REDUCED_TABLE's comment for
    why this is the numerically correct thing to interpolate near t=1."""
    return np.interp(t, t_table, me2_table)


@njit(fastmath=True, cache=True)
def inv_chi_par_reduced(t, me2):
    """1 / chi_par_reduced, from m_e^2 -- the reciprocal is what the callers
    actually want, and unlike chi_par_reduced itself it is FINITE at t = 1
    (chi diverges at the critical point, so its inverse simply goes to 0)."""
    if t < 1.0 and me2 > 0.0:
        Bp = 1.0 - me2
        return (t - Bp) / Bp
    return t - 1.0


@njit(fastmath=True, cache=True)
def chi_par_reduced(t, me):
    """The DIMENSIONLESS part of the S=1/2 longitudinal susceptibility, as a
    function of reduced temperature alone -- `chi_par = (mu/(K_B*Tc)) *
    chi_par_reduced(t, me)` restores the per-material prefactor. Derived by
    substituting T = Tc*t into `mean_field_llb.chi_par_s12` and simplifying;
    same two branches, same critical-amplitude ratio at t=1.
    """
    Bp = 1.0 - me * me
    if t < 1.0:
        return Bp / (t - Bp)
    return 1.0 / (t - 1.0)


@njit(fastmath=True, cache=True)
def alpha_longitudinal(t, lam):
    return 2.0 * lam * t / 3.0


@njit(fastmath=True, cache=True)
def alpha_perpendicular(t, lam):
    if t < 1.0:
        return lam * (1.0 - t / 3.0)
    return 2.0 * lam * t / 3.0


@njit(fastmath=True, cache=True)
def _llb_coeff_reduced(t, me2, mag2):
    """The DIMENSIONLESS longitudinal-field coefficient, written so that
    neither branch ever divides by zero or subtracts two large near-equal
    numbers. `H_long = (K_B*Tc/mu_at) * _llb_coeff_reduced(...) * m`.

    ALGEBRAICALLY IDENTICAL to the literal textbook forms, just pre-cancelled.
    Substituting chi = (mu/(K_B Tc)) * Bp/(t-Bp) below t=1, and
    chi = (mu/(K_B Tc))/(t-1) above it, into

        below:  (1/(2 chi)) (1 - m^2/m_e^2)
        above:  -(1/chi) (1 + (3/5)(m^2/(t-1)))

    turns the 1/chi factor into an explicit multiplication that CANCELS the
    1/(t-1) the bracket carries, giving the two forms coded below. Written
    literally instead, the above-T_C branch evaluates 1/(t-1) at t == 1.0
    exactly and raises ZeroDivisionError -- not a hypothetical, this is a
    hard crash confirmed directly, and T == T_C is squarely inside the
    regime a demagnetization run explores. Pre-cancelling removes the
    singularity rather than guarding it with an epsilon.

    Both branches remain finite at t = 1 but do NOT agree there (-m^2/3
    from below, -(3/5)m^2 from above): that is the standard mean-field
    critical-amplitude ratio, the same factor-of-~2 jump `mean_field_llb.
    chi_par` documents, not a defect introduced here.
    """
    if t < 1.0 and me2 > 0.0:
        Bp = 1.0 - me2
        A = t - Bp                      # = t - 1 + m_e^2, ~ 2(1-t) > 0
        return A * (me2 - mag2) / (2.0 * Bp * me2)
    return -((t - 1.0) + 0.6 * mag2)


@njit(fastmath=True, cache=True)
def _llb_longitudinal_field(mx, my, mz, ms, T, Tc, mu_at, t_table, me2_table):
    """The ONE extra field term LLB has and LLG does not: relaxes |m| toward
    the mean-field equilibrium m_e(T). Added on top of the SAME `H_eff`
    `_effective_field` already assembled (external + anisotropy + exchange +
    magnetoelastic) -- it enters both the precession and the longitudinal
    damping term below, exactly as `H_ext` etc. do.

    Same physics as `llb_single_spin_numba.effective_field`'s coefficient,
    already validated there (self-check: relaxes to m_e(T) from both sides);
    the reduced-temperature m_e^2 table and the pre-cancelled algebra in
    `_llb_coeff_reduced` are what is new.
    """
    if Tc <= 0.0 or ms <= 0.0:
        return 0.0, 0.0, 0.0
    t = T / Tc
    me2 = m_e_sq_reduced_lookup(t, t_table, me2_table)
    mag2 = mx * mx + my * my + mz * mz
    coeff = (K_B * Tc / mu_at) * _llb_coeff_reduced(t, me2, mag2)
    return coeff * mx, coeff * my, coeff * mz


@njit(fastmath=True, cache=True)
def _llb_longitudinal_field_coupled(magA, magB, T, J0_AA, J0_BB, J0_AB, mu_A,
                                    mu_B, T_table, mA_table, mB_table):
    """Two-sublattice longitudinal field, LINEAR response about the coupled
    equilibrium -- NOT the exact single-sublattice quartic form generalised.

    The validated single-sublattice field, H_long = (1/(2 chi))(1 - m^2/me^2)
    m, comes from a quartic Landau expansion specific to ONE order
    parameter; the analogous expansion in TWO coupled order parameters is a
    real derivation this project does not have in hand with confidence, so
    it is not guessed at. What IS derived and checked (`coupled_chi_matrix`,
    verified against a finite difference of the coupled equilibrium solve
    under a perturbing field) is the LINEAR response matrix chi = dm/dH at
    equilibrium -- and expanding the single-sublattice quartic form itself
    around m=me to leading order in the deviation reproduces EXACTLY
    H_long ~ -(1/chi)(m - me), i.e. the two forms already agree to leading
    order in the single-sublattice case. Using that same linear form here,
    H_long = -chi^-1 (m - m_e), is therefore a consistent, LEADING-ORDER
    approximation, exact for small deviations from equilibrium and
    reproducing the correct coupled equilibrium exactly (H_long=0 there),
    but NOT capturing the same large-deviation nonlinear saturation the
    single-sublattice form does. Flagged here rather than hidden, the same
    way `mean_field_llb.py` flags its own unresolved damping-form gap.

    Only the LONGITUDINAL (z, in the local easy-axis frame) component is
    treated this way, matching how `_llb_longitudinal_field` only returns a
    field along m itself for the single-sublattice case -- this function
    returns a scalar pair (one per sublattice), added along each
    sublattice's own m in the caller, not a general 3-vector.
    """
    mA_e, mB_e = _coupled_me_lookup(T, T_table, mA_table, mB_table)
    # Evaluated AT EQUILIBRIUM (mA_e, mB_e), NOT at the current (magA, magB)
    # -- a Taylor expansion linearises around the FIXED POINT, mirroring
    # exactly how `_llb_longitudinal_field` passes `me` (not `mag`) to
    # `chi_par_reduced`. Evaluating away from equilibrium was tried first
    # and is a real bug, not a style choice: at some (magA, magB) far from
    # (mA_e, mB_e) the resulting matrix is not even positive definite (its
    # determinant can go negative), turning the intended restoring force
    # into a runaway one -- confirmed directly, this collapsed both
    # sublattices toward zero instead of relaxing to equilibrium.
    chi_AA_r, chi_AB_r, chi_BA_r, chi_BB_r = coupled_chi_matrix(
        mA_e, mB_e, T, J0_AA, J0_BB, J0_AB)
    chi_AA = (mu_A / K_B) * chi_AA_r
    chi_AB = (mu_B / K_B) * chi_AB_r
    chi_BA = (mu_A / K_B) * chi_BA_r
    chi_BB = (mu_B / K_B) * chi_BB_r
    det = chi_AA * chi_BB - chi_AB * chi_BA
    # abs(): `magA`/`magB` (the caller's vector norms, |m_A|, |m_B|) are
    # always >= 0, but the coupled table's mB_e is SIGNED -- negative for
    # the antiparallel sublattice of a ferrimagnet, by construction of the
    # equilibrium equations (m_B = tanh((J0_BB m_B + J0_AB m_A)/T) picks up
    # J0_AB's sign). Comparing a magnitude against a signed value is a real
    # bug, not a convention mismatch -- confirmed directly, it left one
    # sublattice stuck near zero regardless of starting point. `coupled_chi_
    # matrix` only depends on m^2 (via D = diag(1-mA^2, 1-mB^2)), so it is
    # exactly invariant to this abs() -- ORIENTATION (parallel vs
    # antiparallel) is handled separately and already, by the vector
    # exchange field `J_inter` (Stage 1); this function only ever needs to
    # know each sublattice's MAGNITUDE relative to its own.
    dA = magA - abs(mA_e)
    dB = magB - abs(mB_e)
    # -chi^-1 @ [dA, dB]; the CALLER scales this by 1/mag and multiplies
    # into the full m vector, matching `_llb_longitudinal_field`'s own
    # `coeff * m` pattern -- these are scalars along whatever direction
    # each sublattice's m currently points, not a general 3-vector.
    hA = -(chi_BB * dA - chi_AB * dB) / det
    hB = -(-chi_BA * dA + chi_AA * dB) / det
    return hA, hB


@njit(fastmath=True, cache=True)
def llb_rhs(m, T, H_ext, gamma, lam, Tc, mu_at, aniso, aniso_exp, aniso_kind,
           aniso_coeff, m_sat, A_exch, thickness, J_inter, me_coeff, me_q,
           eta_zz, t_table, me2_table, J0_AB, T_table_c, mA_table_c,
           mB_table_c, H_eff, out):
    """dm/dt for LLB, per site and sublattice.

        dm/dt = gamma [ m x H_eff + (alpha_perp/|m|^2) m x (m x H_eff)
                        - (alpha_par/|m|^2) (m . H_eff) m ]

    Matches upstream `LLB` (`simulations/magnetization.py:751`) exactly in
    convention -- no |m| prefactor on gamma, damping divided by |m|^2 rather
    than clamped -- NOT `llg_rhs`'s convention, which does have that
    prefactor (see `_cross_products`'s docstring for why the two are kept
    separate rather than forced through one shared function). `T` is (N, S):
    LLB's own longitudinal relaxation is driven by one temperature (the
    convention `llb_single_spin_numba.py` already uses), not the two-
    temperature electron/phonon split M3TM needs.
    """
    n = m.shape[0]
    n_sub = m.shape[1]
    _effective_field(m, H_ext, aniso, aniso_exp, aniso_kind, aniso_coeff,
                     m_sat, A_exch, thickness, J_inter, me_coeff, me_q,
                     eta_zz, H_eff)
    for i in range(n):
        # Two-sublattice ferrimagnet: the coupled longitudinal field needs
        # BOTH sublattices' current magnitude at once (Stage 5's chi matrix
        # and coupled equilibrium are functions of (mag_A, mag_B) jointly),
        # so it is computed once per site here rather than inside the
        # per-sublattice loop below.
        if n_sub == 2:
            magA = np.sqrt(m[i, 0, 0]**2 + m[i, 0, 1]**2 + m[i, 0, 2]**2)
            magB = np.sqrt(m[i, 1, 0]**2 + m[i, 1, 1]**2 + m[i, 1, 2]**2)
            hA, hB = _llb_longitudinal_field_coupled(
                magA, magB, T[i, 0], Tc[i, 0], Tc[i, 1], J0_AB[i],
                mu_at[i, 0], mu_at[i, 1], T_table_c, mA_table_c, mB_table_c)
            coeff_long = (hA / magA, hB / magB)
        for a in range(n_sub):
            mx, my, mz = m[i, a, 0], m[i, a, 1], m[i, a, 2]
            if n_sub == 2:
                c = coeff_long[a]
                hlx, hly, hlz = c * mx, c * my, c * mz
            else:
                hlx, hly, hlz = _llb_longitudinal_field(
                    mx, my, mz, m_sat[i, a], T[i, a], Tc[i, a], mu_at[i, a],
                    t_table, me2_table)
            hx = H_eff[i, a, 0] + hlx
            hy = H_eff[i, a, 1] + hly
            hz = H_eff[i, a, 2] + hlz
            mag2 = mx * mx + my * my + mz * mz
            px, py, pz, dx, dy, dz = _cross_products(mx, my, mz, hx, hy, hz)
            t = T[i, a] / Tc[i, a] if Tc[i, a] > 0.0 else 1e300
            a_perp = alpha_perpendicular(t, lam[i, a])
            a_par = alpha_longitudinal(t, lam[i, a])
            # THE LONGITUDINAL TERM MUST NOT SEE THE INTRA-CELL EXCHANGE
            # FIELD. That molecular field is ALREADY inside the coupled
            # mean-field equilibrium this term relaxes toward (it is what
            # J0_AB puts into the coupled equations), so letting the
            # longitudinal damping respond to it as well counts it twice --
            # and it is not a small double-count: for GdFe-like parameters it
            # is ~100 T against an external field of ~0.1 T, and it pumped
            # |m| UP toward saturation while the sample was being HEATED.
            # Subtracted only from the longitudinal projection; the
            # precession and transverse damping above keep the full field,
            # since holding the two sublattices antiparallel is exactly what
            # that field is there to do. The INTERLAYER exchange (A_exch) is
            # deliberately NOT subtracted: it is a real spatial gradient
            # between neighbouring cells, absent from the local mean field,
            # so it genuinely should drive a longitudinal response.
            hlx_x, hlx_y, hlx_z = 0.0, 0.0, 0.0
            if n_sub == 2 and J_inter[i, a] != 0.0 and m_sat[i, a] > 0.0:
                b = 1 - a
                _c = 2.0 * J_inter[i, a] / m_sat[i, a]
                hlx_x = _c * m[i, b, 0]
                hlx_y = _c * m[i, b, 1]
                hlx_z = _c * m[i, b, 2]
            mH = (mx * (hx - hlx_x) + my * (hy - hlx_y) + mz * (hz - hlx_z))
            g = gamma[i, a]
            out[i, a, 0] = g * (px + (a_perp / mag2) * dx - (a_par / mag2) * mH * mx)
            out[i, a, 1] = g * (py + (a_perp / mag2) * dy - (a_par / mag2) * mH * my)
            out[i, a, 2] = g * (pz + (a_perp / mag2) * dz - (a_par / mag2) * mH * mz)


@njit(fastmath=True, cache=True)
def run_llb(m, steps, dt, t_start, delays, temp, H_ext, gamma, lam, Tc,
           mu_at, aniso, aniso_exp, aniso_kind, aniso_coeff, m_sat, A_exch,
           thickness, J_inter, me_coeff, me_q, eta_zz_table, t_table,
           me2_table, J0_AB, T_table_c, mA_table_c, mB_table_c):
    """Advance `m` (N, S, 3) by `steps` RK4 steps, in place -- structurally
    identical to `run_llg`, just calling `llb_rhs` and taking one
    temperature table instead of two."""
    n = m.shape[0]
    n_sub = m.shape[1]
    H_eff = np.zeros((n, n_sub, 3))
    k1 = np.zeros((n, n_sub, 3))
    k2 = np.zeros((n, n_sub, 3))
    k3 = np.zeros((n, n_sub, 3))
    k4 = np.zeros((n, n_sub, 3))
    tmp = np.zeros((n, n_sub, 3))
    n_delays = len(delays)

    t_now = t_start
    for _ in range(steps):
        idx = 0
        while idx < n_delays - 1 and delays[idx + 1] <= t_now:
            idx += 1
        T = temp[idx]
        eta_zz = eta_zz_table[idx]

        llb_rhs(m, T, H_ext, gamma, lam, Tc, mu_at, aniso, aniso_exp,
               aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
               me_coeff, me_q, eta_zz, t_table, me2_table, J0_AB, T_table_c,
               mA_table_c, mB_table_c, H_eff, k1)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k1[i, a, c]
        llb_rhs(tmp, T, H_ext, gamma, lam, Tc, mu_at, aniso, aniso_exp,
               aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
               me_coeff, me_q, eta_zz, t_table, me2_table, J0_AB, T_table_c,
               mA_table_c, mB_table_c, H_eff, k2)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k2[i, a, c]
        llb_rhs(tmp, T, H_ext, gamma, lam, Tc, mu_at, aniso, aniso_exp,
               aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
               me_coeff, me_q, eta_zz, t_table, me2_table, J0_AB, T_table_c,
               mA_table_c, mB_table_c, H_eff, k3)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + dt * k3[i, a, c]
        llb_rhs(tmp, T, H_ext, gamma, lam, Tc, mu_at, aniso, aniso_exp,
               aniso_kind, aniso_coeff, m_sat, A_exch, thickness, J_inter,
               me_coeff, me_q, eta_zz, t_table, me2_table, J0_AB, T_table_c,
               mA_table_c, mB_table_c, H_eff, k4)

        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    m[i, a, c] += (dt / 6.0) * (k1[i, a, c] + 2.0 * k2[i, a, c]
                                                + 2.0 * k3[i, a, c] + k4[i, a, c])
        t_now += dt
    return m


def max_step_llb(temp_trajectory, Tc, lam, mu_at, m_sat, mag0, gamma=None,
                 safety=0.05):
    """Largest RK4 step BOTH of LLB's clocks will tolerate: precession
    (which the longitudinal field itself feeds, since it adds to H_eff --
    unlike M3TM's bare scalar rate, this is a genuine field contribution)
    and the longitudinal relaxation rate itself, scanned across the whole
    temperature trajectory rather than one snapshot (same reasoning as
    `max_step_longitudinal`: the worst case over time, not at t=0, is what
    can silently break the integration).

    `mag0` (per site, the ACTUAL starting |m|, not an assumed worst case of
    1) matters far more here than it sounds like it should: chi_par shrinks
    fast well below T_C (checked directly for Ni-like parameters: chi(300 K)
    with T_C=634 K comes out ~1e-4, so 1/(2 chi) ~ 5000), so the below-T_C
    bracket (1 - mag2/me(T)^2) swinging from ~0 (mag0 near its OWN
    equilibrium, as it should be if the caller starts there) to the naive
    worst case of mag2=1 changes the resulting field by two orders of
    magnitude -- 0.16 fs versus a step some 10x looser -- even though a
    system sitting near room temperature was never actually going to move
    that far in one step. `llb_single_spin_numba.max_step_precession` avoids
    exactly this by using the real `m0` throughout rather than a hypothetical
    extreme; this generalises that same fix rather than reintroducing the
    over-conservative version. It stays a genuine bound, not a shortcut: as T
    rises toward T_C while `mag0` stays fixed at its start-of-run value, the
    bracket grows correctly to reflect m lagging a dropping m_e(T), which is
    the real transient the bound exists to catch.

    A plain Python setup-time function, not a kernel -- called once per
    simulation, so looping over sites and temperature samples in Python is
    fine.
    """
    Tc = np.asarray(Tc, dtype=float).reshape(-1)
    lam = np.asarray(lam, dtype=float).reshape(-1)
    mu_at = np.asarray(mu_at, dtype=float).reshape(-1)
    m_sat = np.asarray(m_sat, dtype=float).reshape(-1)
    mag2_0 = np.asarray(mag0, dtype=float).reshape(-1) ** 2
    if gamma is None:
        gamma = GAMMA_E
    gamma = np.asarray(gamma, dtype=float).reshape(-1)
    if gamma.size == 1:
        gamma = np.full(Tc.shape, gamma.item())
    good = (Tc > 0) & (m_sat > 0)
    if not np.any(good):
        return np.inf

    omega = 0.0
    rate = 0.0
    for T in np.atleast_1d(temp_trajectory).ravel():
        for j in np.flatnonzero(good):
            t = T / Tc[j]
            me2 = float(m_e_sq_reduced_lookup(t, T_REDUCED_TABLE, ME2_REDUCED_TABLE))
            scale = K_B * Tc[j] / mu_at[j]              # = 1/chi's prefactor
            mag2 = mag2_0[j]
            # |H_long| at the ACTUAL starting magnitude (see docstring for
            # why mag2=1 is not a safe stand-in here), not the exact field at
            # every later time -- still an over-estimate for the SAME reason
            # the rest of this module's bounds are: it can only make the step
            # too small, never too large, since |m| only departs further from
            # `mag0` as the trajectory is integrated. Shares
            # `_llb_coeff_reduced` with the kernel rather than restating the
            # formula, so the bound cannot drift out of sync with the field
            # it is supposed to bound.
            h_long = abs(scale * float(_llb_coeff_reduced(t, me2, mag2)))
            omega = max(omega, abs(gamma[j]) * h_long)
            a_long = float(alpha_longitudinal(t, lam[j]))
            # 1/chi, not chi -- finite at t=1 (chi diverges there), so no
            # divide-by-zero and no need to skip the critical point.
            inv_chi = scale * abs(float(inv_chi_par_reduced(t, me2)))
            rate = max(rate, abs(gamma[j]) * a_long * inv_chi)

    dt_prec = safety * 2.8 / omega if omega > 0.0 else np.inf
    dt_long = safety * 2.8 / rate if rate > 0.0 else np.inf
    return min(dt_prec, dt_long)


# ---------------------------------------------------------------------------
# LLB: coupled two-sublattice mean field (Stage 5) -- ferrimagnets.
# ---------------------------------------------------------------------------
#
# The single-sublattice table above is UNIVERSAL (built once, in reduced
# temperature, valid for any T_C) because one number, T_C, fully sets the
# problem. A ferrimagnet's two sublattices are coupled through THREE
# independent numbers -- J0_AA, J0_BB (each sublattice's own molecular-field
# constant) and J0_AB (the inter-sublattice coupling, usually negative for a
# ferrimagnet) -- so there is no single reduced variable that makes one
# table serve every material the way t = T/T_C did. The table built below is
# therefore built PER MATERIAL (per J0 triple), not once at import time.
#
# Reference: Atxitia et al., Phys. Rev. B 86, 104414 (2012).

def curie_temp_eff(J0_AA, J0_BB, J0_AB):
    """T_C of the COUPLED system -- not either sublattice's own would-be T_C.

    Linearising the coupled equilibrium equations at m -> 0 (tanh(x) -> x)
    turns them into the eigenvalue problem T [m_A; m_B] = J [m_A; m_B] with
    J = [[J0_AA, J0_AB], [J0_AB, J0_BB]]; T_C,eff is its LARGEST eigenvalue.
    Closed form for a real symmetric 2x2 matrix, no need for `np.linalg.eig`.
    """
    avg = 0.5 * (J0_AA + J0_BB)
    disc = np.sqrt(0.25 * (J0_AA - J0_BB) ** 2 + J0_AB ** 2)
    return avg + disc


def _picard_solve(T, J0_AA, J0_BB, J0_AB, guess, tol=1e-10, max_iter=500000, mix=0.3):
    """Fixed-point (Picard) iteration on the coupled equilibrium equations,
    used instead of `scipy.optimize.fsolve`.

    A general-purpose Newton-type solver (`fsolve`) turned out to be the
    wrong tool here, confirmed by two separate failures: it converges to the
    UNSTABLE trivial root (0, 0) when seeded at the coldest point (where the
    true moment is near 1, not near 0), and it fails to make progress at all
    exactly at T_C,eff, where the Jacobian is poorly conditioned. Simple
    under-relaxed iteration of the equilibrium equations themselves --
    mA <- tanh((J0_AA mA + J0_AB mB)/T), same for mB -- is what mean-field
    theory is actually solved with in practice, and it is far more robust
    here: started away from (0, 0), it is naturally drawn toward the STABLE
    fixed point rather than an arbitrary root, and it does not depend on a
    well-conditioned Jacobian anywhere, including at T_C,eff itself. `mix`
    under-relaxes each step (mix=1 would be plain Picard iteration, which
    can oscillate rather than converge close to T_C,eff).
    """
    mA, mB = guess
    for _ in range(max_iter):
        mA_new = np.tanh((J0_AA * mA + J0_AB * mB) / T)
        mB_new = np.tanh((J0_BB * mB + J0_AB * mA) / T)
        mA_next = mix * mA_new + (1.0 - mix) * mA
        mB_next = mix * mB_new + (1.0 - mix) * mB
        if abs(mA_next - mA) < tol and abs(mB_next - mB) < tol:
            return mA_next, mB_next
        mA, mB = mA_next, mB_next
    raise RuntimeError(f'Picard iteration did not converge at T={T:.3f} '
                       f'(last step: mA={mA:.6f}, mB={mB:.6f})')


def build_coupled_equilibrium_table(J0_AA, J0_BB, J0_AB, n=300, t_min=0.08):
    """(m_A(T), m_B(T)) on a grid uniform in s = sqrt(1 - T/T_C,eff), solved
    by CONTINUATION: each temperature's Picard iteration is seeded from the
    PREVIOUS temperature's converged solution, so a COMPENSATION POINT (a
    temperature where the NET moment crosses zero while neither m_A nor m_B
    individually does) is tracked correctly -- the solution is smooth in
    (m_A, m_B) space even where the net moment is not, which a per-component
    root-finder scanning m_A - m_B for a sign change would not handle.

    REQUIRES J0_AB != 0 -- not a real restriction, since J0_AB = 0 is not a
    ferrimagnet (it is two independent ferromagnets). Checked directly: at
    EXACTLY zero coupling, once continuation carries a sublattice's moment
    through a stretch of temperature where it is correctly zero (above its
    own, lower, would-be T_C but still below the other sublattice's, hence
    below T_C,eff), that zero is an exact fixed point of its own decoupled
    equation and Picard iteration can never move away from it again, even
    after crossing back below that sublattice's own T_C where it should
    reawaken. Any genuinely nonzero J0_AB breaks that fixed point (confirmed
    directly at J0_AB=1e-3, matching two independent single-sublattice
    tables to 4 significant figures) because the OTHER sublattice's nonzero
    moment then induces a nonzero molecular field regardless.

    Returns (T_table, mA_table, mB_table), ascending in T (T_table[0] is the
    coldest point, matching the single-sublattice table's convention so
    `np.interp` needs no special-casing).

    THE s-GRID STOPS SHORT OF s=0 (BEFORE THE FINAL CLIP POINT), UNLIKE THE
    SINGLE-SUBLATTICE TABLE. That table's `brentq` is a bisection on the
    ORIGINAL nonlinear residual and is immune to how close to T_C the target
    is. Picard iteration is not: its convergence rate is set by how close
    the map's derivative is to 1, which -> 1 at T_C itself (critical slowing
    down) -- confirmed directly, a point 0.007 K below T_C,eff=634 K did not
    converge in 500,000 iterations. `s_floor` keeps the closest ITERATED
    point a safe distance from T_C,eff; only the exact clip point at s=0
    goes all the way to it, same as the single-sublattice table.
    """
    Tc_eff = curie_temp_eff(J0_AA, J0_BB, J0_AB)
    s_max = np.sqrt(1.0 - t_min)
    s_floor = 0.03
    s_grid = np.empty(n)
    s_grid[:-1] = np.linspace(s_max, s_floor, n - 1)
    s_grid[-1] = 0.0
    T_grid = Tc_eff * (1.0 - s_grid ** 2)

    mA = np.empty(n)
    mB = np.empty(n)
    # T_grid[-1] = T_C,eff exactly (s=0): the ordered solution IS (0,0)
    # there, clipped directly rather than iterated, same as the
    # single-sublattice table's own s=0 point.
    mA[-1], mB[-1] = 0.0, 0.0
    # March from just BELOW T_C,eff (small moment) DOWN to `t_min` (moment
    # near 1) -- i.e. BACKWARDS through T_grid, which is stored ascending.
    # NOT `0.05 * np.sign(J0_AB)`: at J0_AB == 0 exactly (the decoupled
    # limit, checked directly against the single-sublattice table),
    # np.sign(0) == 0 seeds sublattice B at EXACTLY its own trivial fixed
    # point (mB = tanh(J0_BB*0/T) = 0 identically when J0_AB = 0), so it
    # never moves for any T -- confirmed directly, this produced an
    # all-zero mB column. `>= 0` sidesteps the zero case entirely.
    guess = (0.05, 0.05 if J0_AB >= 0 else -0.05)
    for i in range(n - 2, -1, -1):
        sol = _picard_solve(T_grid[i], J0_AA, J0_BB, J0_AB, guess)
        mA[i], mB[i] = sol
        guess = sol
    return T_grid, mA, mB


@njit(cache=True)
def _coupled_me_lookup(T, T_table, mA_table, mB_table):
    return np.interp(T, T_table, mA_table), np.interp(T, T_table, mB_table)


@njit(cache=True)
def coupled_chi_matrix(mA, mB, T, J0_AA, J0_BB, J0_AB):
    """The 2x2 longitudinal susceptibility matrix, dm/dh at fixed T.

    Differentiating the coupled equilibrium equations against a small
    perturbing field on each sublattice gives
    chi = (I - (D/T) J)^-1 (D/T), D = diag(1 - mA^2, 1 - mB^2), J the same
    coupling matrix `curie_temp_eff` diagonalises. The OFF-DIAGONAL term
    chi_AB is not a refinement to drop: it is what lets a field (or a
    temperature change) on ONE sublattice move the other, which is the
    entire physical point of treating them as coupled rather than as two
    independent single-sublattice problems. Verified against a finite
    difference of `build_coupled_equilibrium_table`'s own residual under a
    perturbing field, not trusted from this derivation alone.
    """
    DA = 1.0 - mA * mA
    DB = 1.0 - mB * mB
    a11 = 1.0 - (DA / T) * J0_AA
    a12 = -(DA / T) * J0_AB
    a21 = -(DB / T) * J0_AB
    a22 = 1.0 - (DB / T) * J0_BB
    det = a11 * a22 - a12 * a21
    # (I - (D/T)J)^-1, then right-multiply by (D/T) = diag(DA/T, DB/T)
    inv11, inv12 = a22 / det, -a12 / det
    inv21, inv22 = -a21 / det, a11 / det
    chi_AA = inv11 * (DA / T)
    chi_AB = inv12 * (DB / T)
    chi_BA = inv21 * (DA / T)
    chi_BB = inv22 * (DB / T)
    return chi_AA, chi_AB, chi_BA, chi_BB
