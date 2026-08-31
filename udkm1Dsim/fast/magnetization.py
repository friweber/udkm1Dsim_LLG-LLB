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
from scipy.constants import k as K_B

# The equilibrium mean field -- Brillouin/Langevin, the reduced-temperature
# tables, the susceptibilities and the coupled two-sublattice solve -- lives
# in mean_field.py. Re-exported here because this module's own kernels and
# several scripts reach for them by these names.
from .mean_field import (  # noqa: F401
    koopmans_dmdt, T_REDUCED_TABLE, ME_REDUCED_TABLE,
    ME2_REDUCED_TABLE, m_e_reduced_lookup, m_e_sq_reduced_lookup,
    inv_chi_par_reduced, chi_par_reduced, alpha_longitudinal,
    alpha_perpendicular, _llb_coeff_reduced, curie_temp_eff,
    _picard_solve, build_coupled_equilibrium_table, _coupled_me_lookup,
    coupled_chi_matrix,
)

# electron gyromagnetic ratio [rad/(s T)], the value udkm1Dsim's LLG uses --
# now the DEFAULT a per-(site, sublattice) `gamma` array is filled with, not a
# constant the kernel itself uses. Fe and Gd have measurably different
# gyromagnetic ratios, which matters once a site can hold more than one
# sublattice (Stage 1 onward); a single-sublattice caller fills `gamma` with
# this value everywhere and gets today's behaviour back exactly.

GAMMA_E = -1.761e11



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
def llg_rhs(m, T_e, T_p, eta_zz, H_ext, mat, tabs, longitudinal,
            H_eff, out):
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
    (gamma, Tc, aniso, aniso_exp, aniso_kind, aniso_coeff, m_sat, A_exch,
     thickness, J_inter, me_coeff, me_q, alpha, R, lam, mu_at, J0_AB) = mat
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
            if longitudinal == LONG_M3TM and R[i, a] > 0.0:
                rate = koopmans_dmdt(mag, T_e[i, a], T_p[i, a], R[i, a], Tc[i, a])
                out[i, a, 0] += mx * rate
                out[i, a, 1] += my * rate
                out[i, a, 2] += mz * rate


# --------------------------------------------------------------------------- #
# The integrator, shared
# --------------------------------------------------------------------------- #
LLG, LLB = 0, 1     # which right-hand side `run_spin` steps

# How LLG's magnitude |m| is allowed to change. LLG itself conserves it -- both
# its terms are cross products with m -- so demagnetization has to come from
# somewhere, and this is the choice of where. LLB needs none of these: its
# longitudinal relaxation is part of its own equation.
LONG_NONE = 0    # |m| conserved; bare LLG, precession and damping only
LONG_M3TM = 1    # Koopmans' rate equation, driven by T_e and T_p
LONG_3TM = 2     # adiabatic: |m| is held at m_e(T_s) of a real spin bath


@njit(fastmath=True, cache=True)
def _workspace(n, n_sub):
    """The RK4 stage buffers, allocated once per call rather than per step.

    A Numba allocation is a real malloc; RK4 touches five of these per step
    and a demagnetization run takes tens of thousands of steps.
    """
    return (np.zeros((n, n_sub, 3)),        # H_eff
            np.zeros((n, n_sub, 3)),        # k1
            np.zeros((n, n_sub, 3)),        # k2
            np.zeros((n, n_sub, 3)),        # k3
            np.zeros((n, n_sub, 3)),        # k4
            np.zeros((n, n_sub, 3)))        # tmp


@njit(fastmath=True, cache=True)
def _rhs(model, longitudinal, m, Ta, Tb, eta_zz, H_ext, mat, tabs,
         H_eff, out):
    """Dispatch to the model's right-hand side.

    The two are NOT merged into one function. Their transverse conventions
    genuinely differ -- LLG scales the whole cross-product term by gamma|m|,
    LLB does not and divides its damping by |m|^2 instead of clamping -- and
    each matches a different upstream equation term for term. Merging them
    would hide a real difference; branching once per RK stage does not.
    """
    if model == LLG:
        llg_rhs(m, Ta, Tb, eta_zz, H_ext, mat, tabs, longitudinal, H_eff, out)
    else:
        llb_rhs(m, Ta, Tb, eta_zz, H_ext, mat, tabs, H_eff, out)


@njit(fastmath=True, cache=True)
def run_spin(model, longitudinal, m, steps, dt, t_start, delays, temp_a,
             temp_b, eta_zz_table, H_ext, mat, tabs):
    """Advance `m` (N, S, 3) by `steps` fixed RK4 steps, in place.

    ONE DRIVER FOR BOTH MODELS. `run_llg` and `run_llb` used to be the same
    forty lines written twice -- the earlier version's own docstring said
    "structurally identical to run_llg" -- with 22- and 27-argument
    signatures that made the duplication hard to see and harder to keep in
    step. The material arrays now travel as one bundle, so what is left is
    the RK4 itself.

    The temperature and strain at time t are taken from the largest delay
    <= t, the same piecewise-constant convention udkm1Dsim's `finderb` lookup
    uses, so both routes see an identical drive. `temp_a`/`temp_b` are
    (n_delays, N, S) -- for LLG the electron and phonon temperatures the
    M3TM rate needs, for LLB one temperature in `temp_a` and `temp_b`
    ignored. `eta_zz_table` is (n_delays, N): one strain per spatial site,
    shared by every sublattice there, since strain is a property of the
    lattice and not of a particular sublattice's spins.

    `mat` is the per-layer material bundle (see `_NumbaMagnetization._bundle`);
    `tabs` is (t_table, me_table, me2_table, T_c, mA_c, mB_c) -- the reduced
    equilibrium tables plus, for a two-sublattice LLB, the coupled ones.
    """
    n = m.shape[0]
    n_sub = m.shape[1]
    H_eff, k1, k2, k3, k4, tmp = _workspace(n, n_sub)
    n_delays = len(delays)
    Tc_arr = mat[1]
    t_table, me_table = tabs[0], tabs[1]

    t = t_start
    for _ in range(steps):
        idx = 0
        while idx < n_delays - 1 and delays[idx + 1] <= t:
            idx += 1
        Ta, Tb = temp_a[idx], temp_b[idx]
        eta_zz = eta_zz_table[idx]

        _rhs(model, longitudinal, m, Ta, Tb, eta_zz, H_ext, mat, tabs, H_eff, k1)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k1[i, a, c]
        _rhs(model, longitudinal, tmp, Ta, Tb, eta_zz, H_ext, mat, tabs, H_eff, k2)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + 0.5 * dt * k2[i, a, c]
        _rhs(model, longitudinal, tmp, Ta, Tb, eta_zz, H_ext, mat, tabs, H_eff, k3)
        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    tmp[i, a, c] = m[i, a, c] + dt * k3[i, a, c]
        _rhs(model, longitudinal, tmp, Ta, Tb, eta_zz, H_ext, mat, tabs, H_eff, k4)

        for i in range(n):
            for a in range(n_sub):
                for c in range(3):
                    m[i, a, c] += (dt / 6.0) * (k1[i, a, c] + 2.0 * k2[i, a, c]
                                                + 2.0 * k3[i, a, c] + k4[i, a, c])

        if longitudinal == LONG_3TM:
            # ADIABATIC, SO A CONSTRAINT RATHER THAN A RATE. With a real spin
            # bath the equilibrium magnitude at the spin temperature is
            # m_e(T_s/T_C), and "adiabatic" means |m| follows it with no lag.
            # An RHS cannot express that -- LLG's own terms conserve |m|
            # exactly -- so it is imposed by operator splitting: RK4 advances
            # the DIRECTION, then the magnitude is reset here. The direction is
            # untouched, which is the point of splitting it this way;
            # precession and transverse damping still see the full field.
            Ts = temp_a[idx]
            for i in range(n):
                for a in range(n_sub):
                    tc = Tc_arr[i, a]
                    if tc <= 0.0:
                        continue
                    me = m_e_reduced_lookup(Ts[i, a] / tc, t_table, me_table)
                    mx, my, mz = m[i, a, 0], m[i, a, 1], m[i, a, 2]
                    mag = np.sqrt(mx * mx + my * my + mz * mz)
                    if mag > 0.0:
                        f = me / mag
                        m[i, a, 0] = mx * f
                        m[i, a, 1] = my * f
                        m[i, a, 2] = mz * f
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
def llb_rhs(m, T, _unused, eta_zz, H_ext, mat, tabs, H_eff, out):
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
    (gamma, Tc, aniso, aniso_exp, aniso_kind, aniso_coeff, m_sat, A_exch,
     thickness, J_inter, me_coeff, me_q, alpha, R, lam, mu_at, J0_AB) = mat
    t_table, me_table, me2_table, T_table_c, mA_table_c, mB_table_c = tabs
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


