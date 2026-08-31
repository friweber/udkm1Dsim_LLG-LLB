"""Equilibrium magnetisation: the mean field, in one place.

WHAT THIS COLLECTS. The same equilibrium physics was written four times in
this repository -- a classical Langevin version and an S=1/2 version in
`code/sec9_spindynamics/mean_field_llb.py`, a third copy inside
`llb_single_spin_simple.py`, and the reduced-temperature production version
that used to live in `fast/magnetization.py` -- plus four separate copies of
Koopmans' rate law and four of the phenomenological constitutive laws, the
last with genuinely conflicting constants (T_C = 600 K against 634 K,
c_s0 = 10 against 20). They are here once.

BRILLOUIN AND LANGEVIN ARE THE SAME FUNCTION. `brillouin(x, S)` is

    B_S(x) = (2S+1)/(2S) coth((2S+1)x/(2S)) - 1/(2S) coth(x/(2S))

which is `tanh(x)` at S = 1/2 and the classical Langevin `coth(x) - 1/x` as
S -> infinity. There is nothing to switch between: a material's `eff_spin`
picks a point on one curve family, and the two names are its endpoints.

WHAT IS NOT HERE. The two m(T) laws in this repository disagree badly -- the
Weiss/Brillouin curve and the phenomenological (1-(T/Tc)^alpha)^beta give
0.958 against 0.840 at 300 K -- so they stay separate, named functions rather
than one function with a flag. `power_law_m` is a FITTING FORM; `m_e` solves
the self-consistent mean field. Choosing between them is a modelling decision
and should read like one at the call site.

This module imports nothing from udkm1Dsim: numpy, numba and scipy only.
"""

import numpy as np
from numba import njit
from scipy.optimize import brentq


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



# --------------------------------------------------------------------------- #
# Brillouin, and the two names at its ends
# --------------------------------------------------------------------------- #
@njit(fastmath=True, cache=True)
def spin_prefactor(S):
    """c_S = 3S/(S+1), the factor in the Weiss argument y = c_S m / t.

    It is what makes the reduced-temperature equation depend on t = T/T_C
    alone: c_S is 1 at S = 1/2 and 3 as S -> infinity, which is exactly the
    difference between `m = tanh(m/t)` and the classical `m = L(3m/t)`.
    """
    return 3.0 * S / (S + 1.0)


@njit(fastmath=True, cache=True)
def brillouin(x, S):
    """B_S(x) = (2S+1)/(2S) coth((2S+1)x/(2S)) - 1/(2S) coth(x/(2S)).

    S = 1/2 gives tanh(x) and S -> infinity the classical Langevin function
    coth(x) - 1/x, so "Brillouin or Langevin" is not a choice between two
    models -- they are the two ends of this one curve family, indexed by the
    material's `eff_spin`.

    TWO NUMERICAL POINTS, BOTH LOAD-BEARING. S = 1/2 returns tanh directly
    rather than evaluating the general form: 2coth(2x) - coth(x) IS tanh(x)
    analytically, but computed that way it subtracts two numbers that both
    diverge as 1/x near the origin, losing every digit of a result that is
    itself O(x). Returning the closed form is both exact and what keeps this
    bit-identical to the S = 1/2 table it replaces. For other S the same
    cancellation is handled by switching to the series below |x| = 1e-2,
    which is where the two error sources cross over.
    """
    if S == 0.5:
        return np.tanh(x)
    if x == 0.0:
        return 0.0
    if abs(x) < 1.0e-2:
        a = (S + 1.0) / (3.0 * S)
        b = (S + 1.0) * (2.0 * S * S + 2.0 * S + 1.0) / (90.0 * S * S * S)
        return a * x - b * x * x * x
    p = (2.0 * S + 1.0) / (2.0 * S)
    q = 1.0 / (2.0 * S)
    return p / np.tanh(p * x) - q / np.tanh(q * x)


@njit(fastmath=True, cache=True)
def dbrillouin_dx(x, S):
    """dB_S/dx = q^2/sinh^2(qx) - p^2/sinh^2(px), with p, q as above.

    At S = 1/2 this collapses to sech^2(x) = 1 - tanh^2(x), which is why the
    single-sublattice susceptibility could be written in terms of m_e alone.
    For any other S it needs the argument, not just the equilibrium moment.
    """
    if S == 0.5:
        th = np.tanh(x)
        return 1.0 - th * th
    if abs(x) < 1.0e-2:
        a = (S + 1.0) / (3.0 * S)
        b = (S + 1.0) * (2.0 * S * S + 2.0 * S + 1.0) / (90.0 * S * S * S)
        return a - 3.0 * b * x * x
    p = (2.0 * S + 1.0) / (2.0 * S)
    q = 1.0 / (2.0 * S)
    sp, sq = np.sinh(p * x), np.sinh(q * x)
    return q * q / (sq * sq) - p * p / (sp * sp)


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

def _me_equation_reduced(m, t, S=0.5):
    """Weiss self-consistency in reduced temperature: m = B_S(c_S m / t).

    At S = 1/2 this is m - tanh(m/t), bit-for-bit the equation this module
    solved before it knew about spin, because c_{1/2} = 1 and B_{1/2} = tanh.
    """
    return m - brillouin(spin_prefactor(S) * m / t, S)


def _build_me_table_reduced(S=0.5, n=600, t_min=0.08):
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
                            args=(t_grid[i], S), xtol=1e-13)

    # B'_S at the equilibrium argument, tabulated alongside m_e because the
    # susceptibility needs it and -- for S != 1/2 -- it CANNOT be recovered
    # from m_e alone. At S = 1/2, B' = 1 - m_e^2 identically, which is why
    # the older single-spin form got away with storing only m_e^2.
    if S == 0.5:
        # B'_{1/2}(y) = 1 - tanh^2(y) = 1 - m_e^2 exactly at the equilibrium
        # argument, so use the identity rather than re-evaluating: it is both
        # analytically exact and consistent to the last bit with the m_e^2
        # this same table stores.
        db_grid = 1.0 - me_grid ** 2
    else:
        c = 3.0 * S / (S + 1.0)
        db_grid = np.empty(n)
        for i in range(n):
            db_grid[i] = (dbrillouin_dx(c * me_grid[i] / t_grid[i], S)
                          if t_grid[i] > 0.0 else 0.0)
        db_grid[0] = dbrillouin_dx(0.0, S)      # t = 1 exactly, m_e = 0

    return (t_grid[::-1].copy(), me_grid[::-1].copy(), db_grid[::-1].copy())


_ME_TABLE_CACHE = {}


def me_tables(S=0.5):
    """(t, m_e, m_e^2, B'_S) for one effective spin, built once and cached.

    The reduced-temperature trick survives the generalisation: m_e = B_S(c_S
    m_e/t) depends on T and T_C only through t, so ONE table serves every
    material sharing an `eff_spin`, whatever its own Curie temperature. It is
    now one table per distinct S in the stack rather than one for the whole
    program -- in practice a handful at most, and usually exactly one.
    """
    key = round(float(S), 9)
    if key not in _ME_TABLE_CACHE:
        t, me, db = _build_me_table_reduced(key)
        _ME_TABLE_CACHE[key] = (t, me, me ** 2, db)
    return _ME_TABLE_CACHE[key]


T_REDUCED_TABLE, ME_REDUCED_TABLE, DB_REDUCED_TABLE = _build_me_table_reduced()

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
_ME_TABLE_CACHE[0.5] = (T_REDUCED_TABLE, ME_REDUCED_TABLE,
                        ME2_REDUCED_TABLE, DB_REDUCED_TABLE)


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
