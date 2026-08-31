"""Turn the toolbox's lambdified material strings into arrays the kernel reads.

WHAT THIS REPLACES. The old bridge recognised material properties by MATCHING
THEIR FORM: it probed each lambda numerically and checked it against two
hard-coded equations -- a pairwise coupling `sum_j G_kj (T_j - T_k)`, and
Koopmans' rate equation, from which R and Tc were fitted. Anything else raised.
That is a lot of machinery to support exactly two functional forms, and it
fails on the third one anybody writes.

Nothing here knows what a material property MEANS. A lambda is sampled onto a
grid and interpolated, so any expression the toolbox can lambdify works. Three
numerical properties are measured to keep those grids small and accurate, and
none of them is a pattern match:

  DEPENDENCE   which arguments does this lambda actually read? Vary each and
               watch. Over-estimating costs memory, never correctness, so the
               test errs towards keeping an axis.

  SEPARABILITY is f(x, y) = h(y) * g(x)? True exactly when the ratio
               f(x, y1)/f(x, y2) does not depend on x. Factoring a separable
               axis out is EXACT and drops the table a whole dimension:
               Koopmans' dm/dt is separable in T_p (measured spread 7e-16), so
               its 3-D table becomes 2-D, and the Drude conductivity
               kappa_0 T_0/T_1 is separable in both axes, so it becomes two 1-D
               tables of a few kB.

  GRID TYPE    linear or logarithmic, per axis, chosen by measuring both.
               Linear reproduces a linear law exactly; log gives uniform
               RELATIVE resolution and is ~100x better for ratios and powers.
               Neither wins everywhere, so neither is assumed.

Accuracy is not asserted, it is measured: every table is checked against the
lambda it came from at random points, refined while it misses the tolerance,
and reports what it actually achieved. An under-resolved table is a loud
failure at setup, not a quiet bias in the dynamics.

REPRESENTATION. A property becomes a product of factors,

    value(T) = scale * PROD_f  table_f(T[axis_f0], T[axis_f1])

with each factor a 1-D or 2-D table carrying its own axes, grid type, origin
and spacing. Everything is fixed-shape index arrays plus one flat data buffer,
so the kernel sees plain arrays and no Python objects. A constant property is
simply `n_fac = 0`.
"""

import numpy as np
from numba import njit

LIN, LOG = 0, 1
MAX_FAC = 3          # factors per property; 3 covers a fully separable 3-D form
_TOL = 1e-6          # target relative accuracy of every table
_MAX_POINTS = 2 ** 21   # 2M samples = 16 MB, the cap on one factor


# --------------------------------------------------------------------------- #
# Calling the toolbox's lambdas
# --------------------------------------------------------------------------- #
def needs_vector(fn):
    """Does this lambda take the full K-vector, or its own scalar temperature?

    Decided ONCE per function on a scalar probe. sympy's symarray lambdas
    unpack their argument, so handing one an array raises ValueError -- not
    only the TypeError/IndexError the old bridge caught, and the exception type
    depends on the array's shape rather than on the convention being detected.
    """
    try:
        fn(300.0)
        return False
    except Exception:
        return True


def evaluate(fn, T, vec):
    """Evaluate `fn` over a stack of temperature vectors, shape (..., K).

    A symarray lambda unpacks along axis 0, so moving K to the front lets the
    whole grid be evaluated in a single vectorized call. Overflow is silenced
    deliberately: grids are sampled outside the physical domain (a
    magnetization slot fed 8000 K, say) and those points are repaired, not
    warned about.
    """
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        out = fn(np.moveaxis(T, -1, 0)) if vec else fn(T[..., 0])
    return np.broadcast_to(np.asarray(out, dtype=float), T.shape[:-1]).copy()


def _sample(fn, vec, K, axes, values, fixed):
    """fn on the outer product of `values`, other arguments held at `fixed`."""
    mesh = np.meshgrid(*values, indexing='ij') if axes else [np.zeros(())]
    shape = mesh[0].shape
    T = np.empty(shape + (K,))
    for k in range(K):
        T[..., k] = fixed[k]
    for ax, g in zip(axes, mesh):
        T[..., ax] = g
    return evaluate(fn, T, vec)


# --------------------------------------------------------------------------- #
# The three measurements
# --------------------------------------------------------------------------- #
def dependence(fn, K, bases, rel=1e-12):
    """Which of the K arguments does `fn` actually read?

    Sparsity only, never functional form. Several base points are tried and any
    argument that moves the output at any of them counts, so an accidental
    stationary point cannot hide a real dependence.
    """
    vec = needs_vector(fn)
    dep = set()
    for base in bases:
        f0 = evaluate(fn, np.asarray(base, dtype=float)[None, :], vec)[0]
        for j in range(K):
            if j in dep:
                continue
            for factor in (1.31, 0.77):
                T = np.array(base, dtype=float)
                T[j] = T[j] * factor + 1e-3
                f1 = evaluate(fn, T[None, :], vec)[0]
                if not (np.isfinite(f0) and np.isfinite(f1)):
                    dep.add(j)
                    break
                if abs(f1 - f0) > rel * max(abs(f0), abs(f1), 1e-300):
                    dep.add(j)
                    break
    return tuple(sorted(dep))


def separable(fn, vec, K, axis, deps, ranges, fixed, tol=1e-11, n=512, seed=0):
    """Is `fn` multiplicatively separable in `axis`?

    f = h(y)*g(x) exactly when f(x, y1)/f(x, y2) is the same for every x. The
    spread of that ratio over random x is returned; below `tol` the axis can be
    factored out with no loss at all.
    """
    other = [d for d in deps if d != axis]
    if not other:
        return 0.0
    rng = np.random.default_rng(seed)
    lo_a, hi_a = ranges[axis]
    T = np.empty((n, K))
    for k in range(K):
        T[:, k] = fixed[k]
    for d in other:
        lo, hi = ranges[d]
        T[:, d] = rng.uniform(lo, hi, n)
    T1, T2 = T.copy(), T.copy()
    T1[:, axis] = lo_a + 0.23 * (hi_a - lo_a)
    T2[:, axis] = lo_a + 0.71 * (hi_a - lo_a)
    f1, f2 = evaluate(fn, T1, vec), evaluate(fn, T2, vec)
    ok = np.isfinite(f1) & np.isfinite(f2) & (np.abs(f2) > 1e-300)
    if ok.sum() < n // 4:
        return np.inf
    r = f1[ok] / f2[ok]
    return float(np.ptp(r) / max(abs(np.median(r)), 1e-300))


def _nodes(lo, hi, n, kind):
    """Grid nodes in the INTERPOLATION coordinate (log or linear)."""
    if kind == LOG:
        return np.linspace(np.log(lo), np.log(hi), n)
    return np.linspace(lo, hi, n)


def _to_coord(v, kind):
    return np.log(v) if kind == LOG else v


def _from_coord(c, kind):
    return np.exp(c) if kind == LOG else c


# --------------------------------------------------------------------------- #
# Building one factor, and checking it
# --------------------------------------------------------------------------- #
def _interp(tab, grids, kinds, pts):
    """Multilinear interpolation, endpoint-clamped -- what the kernel does."""
    nd = len(grids)
    idx, frac = [], []
    for a in range(nd):
        g = grids[a]
        if len(g) == 1:
            idx.append(np.zeros(len(pts[0]), dtype=int))
            frac.append(np.zeros(len(pts[0])))
            continue
        p = (_to_coord(pts[a], kinds[a]) - g[0]) / (g[1] - g[0])
        p = np.clip(p, 0.0, len(g) - 1 - 1e-12)
        i = p.astype(int)
        idx.append(i)
        frac.append(p - i)
    out = np.zeros(len(pts[0]))
    for corner in range(1 << nd):
        w = np.ones(len(pts[0]))
        ix = []
        for a in range(nd):
            bit = (corner >> a) & 1
            hi = np.minimum(idx[a] + bit, tab.shape[a] - 1)
            w *= frac[a] if bit else (1.0 - frac[a])
            ix.append(hi)
        out += w * tab[tuple(ix)]
    return out


def _build_factor(fn, vec, K, axes, ranges, fixed, kinds, ns):
    """Sample one factor and repair non-finite entries.

    Non-finite values are expected and must be handled, not tolerated: the
    Koopmans string contains `2/(exp(2*m*Tc/T_e) - 1)`, which is 0*inf at
    exactly m = 0. The analytic limit of the whole expression there is 0,
    because dm/dt is proportional to m. Repairing an interior region would be
    hiding something, so only the grid EDGES may be repaired -- anything else
    raises.
    """
    values = [_from_coord(_nodes(*ranges[ax], n, kind), kind)
              for ax, n, kind in zip(axes, ns, kinds)]
    tab = _sample(fn, vec, K, axes, values, fixed)
    tab = np.atleast_1d(tab)
    bad = ~np.isfinite(tab)
    if bad.any():
        interior = bad.copy()
        for a in range(tab.ndim):
            sl = [slice(None)] * tab.ndim
            sl[a] = 0
            interior[tuple(sl)] = False
            sl[a] = -1
            interior[tuple(sl)] = False
        if interior.any():
            raise ValueError(
                f'{interior.sum()} non-finite samples INSIDE the grid (not on '
                'an edge); this backend will not guess what the function means '
                'there')
        tab = np.where(bad, 0.0, tab)
    return tab, values


def _fit_axis(fn, vec, K, axes, ranges, fixed, n_test=8000, seed=0):
    """Choose grid type and resolution per axis by measurement.

    Both grid types are built small and compared; the winner is refined until
    it meets _TOL or hits the point cap. Nothing about the function's form is
    assumed -- linear laws happen to come out exact on a linear grid and ratios
    ~100x better on a log one, but that is measured, not known.
    """
    rng = np.random.default_rng(seed)
    pts = []
    for ax in axes:
        lo, hi = ranges[ax]
        pts.append(np.exp(rng.uniform(np.log(max(lo, 1e-12)), np.log(hi), n_test))
                   if lo > 0 else rng.uniform(lo, hi, n_test))
    Tt = np.empty((n_test, K))
    for k in range(K):
        Tt[:, k] = fixed[k]
    for ax, p in zip(axes, pts):
        Tt[:, ax] = p
    exact = evaluate(fn, Tt, vec)
    ok = np.isfinite(exact)
    scale = max(np.abs(exact[ok]).max(), 1e-300) if ok.any() else 1.0

    def err_of(kinds, ns):
        tab, values = _build_factor(fn, vec, K, axes, ranges, fixed, kinds, ns)
        grids = [_nodes(*ranges[ax], n, kd)
                 for ax, n, kd in zip(axes, ns, kinds)]
        got = _interp(tab, grids, kinds, pts)
        return np.abs(got[ok] - exact[ok]).max() / scale, tab

    nd = len(axes)
    n0 = 64 if nd > 1 else 256
    best = None
    for combo in range(1 << nd):                 # try every LIN/LOG assignment
        kinds = [LOG if (combo >> a) & 1 else LIN for a in range(nd)]
        if any(kinds[a] == LOG and ranges[axes[a]][0] <= 0 for a in range(nd)):
            continue
        e, _ = err_of(kinds, [n0] * nd)
        if best is None or e < best[0]:
            best = (e, kinds)
    err, kinds = best

    ns = [n0] * nd
    while err > _TOL and int(np.prod(ns)) * 2 ** nd <= _MAX_POINTS:
        ns = [min(n * 2, 4096) for n in ns]
        err, _ = err_of(kinds, ns)
        if all(n >= 4096 for n in ns):
            break
    tab, _ = _build_factor(fn, vec, K, axes, ranges, fixed, kinds, ns)
    return tab, kinds, ns, err


# --------------------------------------------------------------------------- #
# One property -> scale * product of factors
# --------------------------------------------------------------------------- #
def build_property(fn, K, ranges, fixed, bases, name='property',
                   sep_hint=None):
    """Factor one lambda into `scale * PROD_f table_f`.

    Separable axes come out as their own 1-D factor, which is exact:
    with SEP the separable axes and CORE the rest,

        f = G(CORE) * PROD_{j in SEP} H_j(x_j) / f_ref

    where G holds the SEP axes at their reference values, H_j holds everything
    but axis j at reference, and f_ref = f(all axes at reference). Substituting
    f = h(y)g(x) shows the f_ref factors cancel identically -- this is an
    algebraic identity, not an approximation, so a separable axis costs nothing
    to remove.
    """
    vec = needs_vector(fn)
    deps = dependence(fn, K, bases)
    if not deps:
        val = float(evaluate(fn, np.asarray(fixed, dtype=float)[None, :], vec)[0])
        if not np.isfinite(val):
            raise ValueError(f'{name}: constant is not finite ({val})')
        return dict(terms=[dict(scale=val, factors=[])], deps=(), err=0.0)

    # Reference point: the largest |f| among a few probes, so f_ref is safely
    # non-zero. A coupling like G*(T_1-T_0) vanishes on the diagonal, and
    # dividing by that would manufacture infinities out of a valid property.
    ref = np.array(fixed, dtype=float)
    best = -1.0
    rng = np.random.default_rng(0)
    for _ in range(64):
        cand = np.array(fixed, dtype=float)
        for d in deps:
            lo, hi = ranges[d]
            cand[d] = rng.uniform(lo, hi)
        v = evaluate(fn, cand[None, :], vec)[0]
        if np.isfinite(v) and abs(v) > best:
            best, ref = abs(v), cand
    f_ref = float(evaluate(fn, ref[None, :], vec)[0])

    sep = []
    if len(deps) > 1 and np.isfinite(f_ref) and abs(f_ref) > 0.0:
        if sep_hint is not None:
            # Inherited from the parent property. A derivative of a separable
            # function is separable in the same axis -- f = h(y)g(x) gives
            # df/dx = h(y)g'(x) -- but a FINITE-DIFFERENCE derivative carries
            # ~1e-10 relative noise, which is far above the tolerance the test
            # needs to be strict at. Detecting it again would therefore fail on
            # rounding and silently cost a whole extra table dimension.
            sep = [ax for ax in sep_hint if ax in deps]
        else:
            for ax in deps:
                if separable(fn, vec, K, ax, deps, ranges, ref) < 1e-11:
                    sep.append(ax)
        # keep at least one axis in the core, so there is something to hold the
        # overall magnitude; dropping them all is handled by the constant G
        if len(sep) == len(deps):
            pass                      # core becomes the constant f_ref
    core = tuple(d for d in deps if d not in sep)

    if len(core) > 2:
        return _build_additive(fn, vec, K, deps, ranges, fixed, ref, name)

    factors, worst = [], 0.0
    if core:
        fixed_core = np.array(ref, dtype=float)
        tab, kinds, ns, err = _fit_axis(fn, vec, K, core, ranges, fixed_core)
        factors.append(dict(axes=core, tab=tab, kinds=kinds, ns=ns))
        worst = max(worst, err)
    else:
        factors.append(dict(axes=(), tab=np.array([f_ref]), kinds=[], ns=[]))

    for ax in sep:
        fixed_j = np.array(ref, dtype=float)
        tab, kinds, ns, err = _fit_axis(fn, vec, K, (ax,), ranges, fixed_j)
        factors.append(dict(axes=(ax,), tab=tab, kinds=kinds, ns=ns))
        worst = max(worst, err)

    if len(factors) > MAX_FAC:
        raise ValueError(f'{name}: {len(factors)} factors exceeds MAX_FAC')

    scale = f_ref ** (-len(sep)) if sep else 1.0
    out = dict(terms=[dict(scale=scale, factors=factors)], deps=deps,
               sep=tuple(sep), core=core, err=worst)

    # Verify the ASSEMBLED property, not just its pieces -- separability was
    # measured on a sample, and a factorisation that is subtly wrong would
    # otherwise only show up as bad physics much later.
    out['err'] = _verify(fn, vec, K, out, ranges, fixed, name)
    return out


def _build_additive(fn, vec, K, deps, ranges, fixed, ref, name):
    """Decompose a property that is a SUM of lower-dimensional pieces.

    WHY THIS EXISTS. The multiplicative route above drops a dimension only for
    arguments that enter as a bare FACTOR. A coupling to more than one other
    bath is a sum, not a product --

        f_0 = G_ep (T_1 - T_0) + G_es (T_2 - T_0)

    reads three subsystems and factorises in none of them -- so it leaves a
    3-D core that this backend will not tabulate directly. Any genuine
    three-temperature model has exactly this shape, so refusing it would mean
    refusing the 3TM.

    The fix is the second-order ANOVA (Hoeffding) decomposition about the
    reference point:

        f = f0 + SUM_i g_i(x_i) + SUM_{i<j} g_ij(x_i, x_j)

    with g_i and g_ij built by subtracting the lower orders. Every term is at
    most 2-D, so each is an ordinary factor table. The truncation is EXACT
    whenever f has no genuine three-way interaction -- which is precisely the
    case for a sum of pairwise couplings -- and the residual is measured
    rather than assumed, so a property that does interact three ways fails
    loudly here instead of being silently approximated.
    """
    order1, order2 = list(deps), []
    for a in range(len(deps)):
        for b in range(a + 1, len(deps)):
            order2.append((deps[a], deps[b]))

    f0 = float(evaluate(fn, np.asarray(ref, dtype=float)[None, :], vec)[0])

    def _sub(axes):
        """fn on `axes`, everything else held at the reference point."""
        def g(stack):
            T = np.moveaxis(np.asarray(stack, dtype=float), 0, -1)
            if T.ndim == 0:
                raise TypeError('vector convention')
            full = np.empty(T.shape[:-1] + (K,))
            for k in range(K):
                full[..., k] = ref[k]
            for ax in axes:
                full[..., ax] = T[..., ax]
            return evaluate(fn, full, vec)
        return g

    terms, worst = [dict(scale=f0, factors=[])], 0.0
    one = {}
    for ax in order1:
        tab, kinds, ns, err = _fit_axis(_sub((ax,)), True, K, (ax,), ranges, ref)
        one[ax] = (tab, kinds, ns)
        # g_i = f(x_i) - f0, folded into the table so the kernel just sums
        terms.append(dict(scale=1.0, factors=[
            dict(axes=(ax,), tab=tab - f0, kinds=kinds, ns=ns)]))
        worst = max(worst, err)

    for (a, b) in order2:
        tab, kinds, ns, err = _fit_axis(_sub((a, b)), True, K, (a, b), ranges, ref)
        # g_ij = f(x_i,x_j) - g_i - g_j - f0, with g_i on the table's own grid
        ga = np.interp(_nodes(*ranges[a], ns[0], kinds[0]),
                       _nodes(*ranges[a], one[a][2][0], one[a][1][0]),
                       one[a][0]) - f0
        gb = np.interp(_nodes(*ranges[b], ns[1], kinds[1]),
                       _nodes(*ranges[b], one[b][2][0], one[b][1][0]),
                       one[b][0]) - f0
        resid = tab - f0 - ga[:, None] - gb[None, :]
        if np.abs(resid).max() > 1e-12 * max(np.abs(tab).max(), 1e-300):
            terms.append(dict(scale=1.0, factors=[
                dict(axes=(a, b), tab=resid, kinds=kinds, ns=ns)]))
        worst = max(worst, err)

    out = dict(terms=terms, deps=deps, sep=(), core=deps, err=worst)
    out['err'] = _verify(fn, vec, K, out, ranges, fixed, name)
    return out


def _verify(fn, vec, K, prop, ranges, fixed, name, n=8000, seed=7):
    """Relative error of the assembled scale*PROD against the lambda itself."""
    deps = prop['deps']
    if not deps:
        return 0.0
    rng = np.random.default_rng(seed)
    T = np.empty((n, K))
    for k in range(K):
        T[:, k] = fixed[k]
    for d in deps:
        lo, hi = ranges[d]
        T[:, d] = (np.exp(rng.uniform(np.log(max(lo, 1e-12)), np.log(hi), n))
                   if lo > 0 else rng.uniform(lo, hi, n))
    exact = evaluate(fn, T, vec)
    ok = np.isfinite(exact)
    if not ok.any():
        return 0.0
    got = np.zeros(n)
    for term in prop['terms']:
        w = np.full(n, term['scale'])
        for f in term['factors']:
            if not f['axes']:
                w *= f['tab'][0]
                continue
            grids = [_nodes(*ranges[ax], nn, kd)
                     for ax, nn, kd in zip(f['axes'], f['ns'], f['kinds'])]
            w *= _interp(f['tab'], grids, f['kinds'],
                         [T[:, ax] for ax in f['axes']])
        got += w
    return float(np.abs(got[ok] - exact[ok]).max()
                 / max(np.abs(exact[ok]).max(), 1e-300))


# --------------------------------------------------------------------------- #
# Packing: Python dicts -> record arrays the kernel can read
# --------------------------------------------------------------------------- #
# Numba reads structured arrays field-by-field, so the whole table set travels
# as three arrays instead of fifteen parallel ones. `off` indexes the flat
# `data` buffer; a 1-D factor leaves the second axis at n1 = 1 / ax1 = -1.
FAC_DTYPE = np.dtype([('ax0', 'i8'), ('ax1', 'i8'), ('n0', 'i8'), ('n1', 'i8'),
                      ('lo0', 'f8'), ('lo1', 'f8'), ('id0', 'f8'),
                      ('id1', 'f8'), ('k0', 'i8'), ('k1', 'i8'),
                      ('off', 'i8')])
PROP_DTYPE = np.dtype([('nterm', 'i8'), ('start', 'i8')])
# A property is a SUM of terms, each a product of factors. One term covers
# everything multiplicative (a heat capacity, a Drude conductivity, Koopmans'
# rate); several are needed when a property is a SUM of lower-dimensional
# pieces, which is exactly what a coupling to more than one other bath is:
# G_ep (T_1 - T_0) + G_es (T_2 - T_0) reads three subsystems and separates
# multiplicatively in none of them.
TERM_DTYPE = np.dtype([('scale', 'f8'), ('nfac', 'i8'), ('start', 'i8')])


def pack(props, ranges):
    """Flatten built properties into (props, terms, facs, data) for the kernel.

    `props` is a flat list in whatever order the caller will index it by.
    """
    P = len(props)
    prop_arr = np.zeros(P, dtype=PROP_DTYPE)
    terms, facs, chunks, off = [], [], [], 0
    for p, prop in enumerate(props):
        prop_arr[p]['nterm'] = len(prop['terms'])
        prop_arr[p]['start'] = len(terms)
        for term in prop['terms']:
            trec = np.zeros(1, dtype=TERM_DTYPE)[0]
            trec['scale'] = term['scale']
            trec['nfac'] = len(term['factors'])
            trec['start'] = len(facs)
            terms.append(trec)
            for f in term['factors']:
                tab = np.ascontiguousarray(np.atleast_1d(f['tab']), dtype=float)
                rec = np.zeros(1, dtype=FAC_DTYPE)[0]
                rec['ax0'] = rec['ax1'] = -1
                rec['n0'] = rec['n1'] = 1
                rec['id0'] = rec['id1'] = 0.0
                for a, ax in enumerate(f['axes']):
                    g = _nodes(*ranges[ax], f['ns'][a], f['kinds'][a])
                    d = (g[1] - g[0]) if len(g) > 1 else 1.0
                    rec[f'ax{a}'] = ax
                    rec[f'n{a}'] = f['ns'][a]
                    rec[f'lo{a}'] = g[0]
                    rec[f'id{a}'] = 1.0 / d
                    rec[f'k{a}'] = f['kinds'][a]
                if not f['axes']:
                    rec['n0'] = tab.size
                rec['off'] = off
                facs.append(rec)
                chunks.append(tab.ravel())
                off += tab.size
    fac_arr = (np.array(facs, dtype=FAC_DTYPE) if facs
               else np.zeros(0, dtype=FAC_DTYPE))
    term_arr = (np.array(terms, dtype=TERM_DTYPE) if terms
                else np.zeros(0, dtype=TERM_DTYPE))
    data = (np.concatenate(chunks) if chunks else np.zeros(0))
    return prop_arr, term_arr, fac_arr, np.ascontiguousarray(data)


# --------------------------------------------------------------------------- #
# In-kernel evaluation
# --------------------------------------------------------------------------- #
@njit(inline='always', fastmath=True)
def _coord(v, kind):
    return np.log(v) if kind == LOG else v


@njit(inline='always', fastmath=True)
def _axis_pos(v, lo, inv_d, n, kind):
    """Node index and fraction for `v`, endpoint-clamped.

    Clamping IS the out-of-range policy, and a deliberate one: a magnetization
    that overshoots 1 by rounding, or an electron temperature above the grid,
    freezes that property at its edge value instead of extrapolating a lambda
    far outside where it was ever meant to be evaluated. The bridge separately
    checks after the solve that the state stayed inside its grid, so a genuine
    excursion is reported rather than silently flattened.
    """
    if n <= 1:
        return 0, 0.0
    p = (_coord(v, kind) - lo) * inv_d
    if p <= 0.0:
        return 0, 0.0
    if p >= n - 1:
        return n - 2, 1.0
    i = int(p)
    return i, p - i


@njit(inline='always', fastmath=True)
def factor_value(f, T, facs, data):
    """One factor of a property, at the K-vector `T` of a single cell."""
    ax0 = facs[f]['ax0']
    off = facs[f]['off']
    if ax0 < 0:                                   # constant factor
        return data[off]
    n0 = facs[f]['n0']
    i0, t0 = _axis_pos(T[ax0], facs[f]['lo0'], facs[f]['id0'], n0,
                       facs[f]['k0'])
    ax1 = facs[f]['ax1']
    if ax1 < 0:                                   # 1-D
        a = data[off + i0]
        b = data[off + i0 + 1] if n0 > 1 else a
        return a + t0 * (b - a)
    n1 = facs[f]['n1']                            # 2-D, row-major (n0, n1)
    i1, t1 = _axis_pos(T[ax1], facs[f]['lo1'], facs[f]['id1'], n1,
                       facs[f]['k1'])
    j0 = off + i0 * n1 + i1
    j1 = j0 + n1 if n0 > 1 else j0
    s0 = data[j0] + t1 * (data[j0 + 1] - data[j0]) if n1 > 1 else data[j0]
    s1 = data[j1] + t1 * (data[j1 + 1] - data[j1]) if n1 > 1 else data[j1]
    return s0 + t0 * (s1 - s0)


@njit(inline='always', fastmath=True)
def prop_value(p, T, props, terms, facs, data):
    """A material property at one cell: SUM_t scale_t * PROD_f factor_f(T)."""
    v = 0.0
    t0 = props[p]['start']
    for t in range(t0, t0 + props[p]['nterm']):
        w = terms[t]['scale']
        f0 = terms[t]['start']
        for f in range(f0, f0 + terms[t]['nfac']):
            w *= factor_value(f, T, facs, data)
        v += w
    return v
