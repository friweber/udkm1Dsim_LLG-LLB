"""Landau-Lifshitz-Gilbert dynamics with a Koopmans (M3TM) longitudinal term.

Upstream 2.4.0 ships :class:`LLB` but no LLG, so this is written rather than
wrapped -- see ``code/udkm1Dsim/PROVENANCE.md``. It plugs into the same
:class:`~udkm1Dsim.simulations.magnetization.Magnetization` base as LLB, which
means it inherits caching, hashing and ``check_initial_magnetization``, and the
two can be driven from identical calling code::

    llg = ud.LLGNumba(S, True)
    llb = ud.LLB(S, True)
    m_llg = llg.get_magnetization_map(delays, temp_map=tm)
    m_llb = llb.get_magnetization_map(delays, temp_map=tm, strain_map=sm)

WHAT DISTINGUISHES THE TWO. Bare LLG conserves ``|m|``: it rotates the
magnetization, it cannot shrink it. LLB adds a longitudinal term that relaxes
``|m|`` toward the mean-field equilibrium ``m_e(T)``, which is what lets it
describe demagnetization at all. This class takes the third route in common
use -- keep LLG's transverse dynamics and bolt on Koopmans' M3TM rate for the
longitudinal part:

.. math::

    \\frac{dm}{dt}\\bigg|_{\\rm long}
        = R\\, m\\, \\frac{T_p}{T_C}\\left[1 - m\\coth\\!\\frac{m T_C}{T_e}\\right]

That rate comes from phonon-mediated Elliott-Yafet spin flips, not from the
mean-field free energy LLB minimises, so the two are physically distinct models
that happen to predict the same observable. Comparing them on one sample is
the point of the spin-dynamics section of the note.

REQUIRED LAYER PROPERTIES. ``curie_temp`` and ``mag_saturation`` always;
``alpha`` (Gilbert damping) and ``R`` (the M3TM rate) for the two terms above
-- both added to :class:`Layer` for this class. ``anisotropy`` /
``aniso_exponent`` and ``exch_stiffness`` are optional and default to zero,
so leaving ``exch_stiffness`` unset is exactly the "uncoupled spins" case.
"""

import numpy as np
from time import time

from .magnetization import Magnetization, LLB
from ._progress import progress
from ..helpers import convert_cartesian_to_polar, convert_polar_to_cartesian
from ..fast import magnetization as _kernel
from scipy.constants import k as K_B

__all__ = ['LLGNumba', 'LLBNumba']


def _q(value, unit, default=0.0):
    """Magnitude of a pint Quantity in `unit`, or a plain float unchanged."""
    if value is None:
        return float(default)
    if hasattr(value, 'to'):
        return float(value.to(unit).magnitude)
    return float(value)


# Magnetic keys a sublattice dict may override; anything it omits falls back
# to the parent layer's own scalar value, so a sublattice only has to state
# what actually differs between the two.
_SUBLATTICE_KEYS = ('curie_temp', 'mag_moment', 'mag_saturation', 'alpha',
                    'R', 'lamda', 'gyro_ratio', 'anisotropy', 'aniso_exponent',
                    'exch_stiffness', 'aniso_type', 'aniso_k1', 'aniso_k2',
                    'mag_elastic_coupling', 'mag_elastic_q')

_ANISO_KINDS = {'axis': 0, 'hexagonal': 1, 'cubic': 2}


def _sub_get(layer, sub, key):
    """Value of `key` for one sublattice: the sublattice's own entry if it has
    one, otherwise the parent layer's scalar."""
    if sub is not None and key in sub:
        return sub[key]
    return getattr(layer, key, None)


def build_kernel_arrays(structure, model):
    """Turn a :class:`Structure` into the flat arrays the numba kernels take.

    ONE builder for both solvers, and for both the ordinary single-sublattice
    case and the two-sublattice (ferrimagnet / antiferromagnet) case -- so
    LLGNumba and LLBNumba cannot drift apart in how they read a structure,
    which they previously could, each having had its own near-duplicate copy
    of this logic.

    `model` is 'llg' or 'llb'; it only selects which of the returned entries
    are filled in with real values versus left inert, never how a shared
    quantity is interpreted.

    Every array comes back shaped (N, S, ...) with S = 1 for an ordinary
    magnet, so the kernels need no special case: S = 1 is not a code path, it
    is just the value the sublattice axis happens to take.
    """
    handles = structure.get_layer_vectors()[2]
    N = len(handles)

    # S is set by the most complex layer in the stack; simpler layers are
    # padded with an inert second sublattice (m_sat = 0, which every kernel
    # loop already skips) rather than being rejected, so a ferrimagnetic film
    # on a plain ferromagnetic buffer is expressible.
    S = max((len(getattr(h, 'sublattices', None) or [None]) for h in handles),
            default=1)
    if S > 2:
        raise NotImplementedError(
            f'at most 2 magnetic sublattices per layer are supported, got {S}. '
            'The mean-field coupled equilibrium and its 2x2 susceptibility '
            'matrix are both written for the two-sublattice case specifically.')

    Tc = np.zeros((N, S))
    alpha = np.zeros((N, S))
    R = np.zeros((N, S))
    lam = np.zeros((N, S))
    mu_at = np.zeros((N, S))
    m_sat = np.zeros((N, S))
    gamma = np.zeros((N, S))
    aniso = np.zeros((N, S, 3))
    aniso_exp = np.zeros((N, S))
    aniso_kind = np.zeros((N, S), dtype=np.int64)
    aniso_coeff = np.zeros((N, S, 2))
    me_coeff = np.zeros((N, S))
    me_q = np.zeros((N, S))
    A_exch_tri = np.zeros((N, S, 3))
    thickness = np.zeros(N)
    J0_AB = np.zeros(N)

    for i, h in enumerate(handles):
        subs = getattr(h, 'sublattices', None)
        thickness[i] = _q(getattr(h, '_thickness', 0.0), 'm')
        J0_AB[i] = _q(getattr(h, 'exch_coupling_inter', 0.0), 'K')
        for a in range(S):
            sub = None
            if subs is not None:
                if a >= len(subs):
                    continue                      # inert padding: m_sat stays 0
                sub = subs[a]
            elif a > 0:
                continue                          # ditto, single-sublattice layer
            Tc[i, a] = _q(_sub_get(h, sub, 'curie_temp'), 'K')
            alpha[i, a] = _q(_sub_get(h, sub, 'alpha'), '')
            R[i, a] = _q(_sub_get(h, sub, 'R'), '1/s')
            lam[i, a] = _q(_sub_get(h, sub, 'lamda'), '')
            mu_at[i, a] = _q(_sub_get(h, sub, 'mag_moment'), 'J/T')
            m_sat[i, a] = _q(_sub_get(h, sub, 'mag_saturation'), 'J/T/m**3')
            g = _q(_sub_get(h, sub, 'gyro_ratio'), '')
            gamma[i, a] = g if g != 0.0 else _kernel.GAMMA_E
            aniso_exp[i, a] = _q(_sub_get(h, sub, 'aniso_exponent'), '')
            an = _sub_get(h, sub, 'anisotropy')
            if an is not None:
                an = an.to('J/m**3').magnitude if hasattr(an, 'to') else np.asarray(an)
                aniso[i, a, :] = np.asarray(an, dtype=float).ravel()[:3]
            kind = _sub_get(h, sub, 'aniso_type') or 'axis'
            if kind not in _ANISO_KINDS:
                raise ValueError(
                    f"unknown aniso_type {kind!r} on layer {i}; "
                    f"expected one of {sorted(_ANISO_KINDS)}")
            aniso_kind[i, a] = _ANISO_KINDS[kind]
            aniso_coeff[i, a, 0] = _q(_sub_get(h, sub, 'aniso_k1'), 'J/m**3')
            aniso_coeff[i, a, 1] = _q(_sub_get(h, sub, 'aniso_k2'), 'J/m**3')
            me_coeff[i, a] = _q(_sub_get(h, sub, 'mag_elastic_coupling'), 'J/m**3')
            me_q[i, a] = _q(_sub_get(h, sub, 'mag_elastic_q'), '')
            # `exch_stiffness` is a 3-vector per the toolbox convention:
            # (at a top interface, in the bulk, at a bottom interface). A
            # scalar is accepted too and broadcast to all three.
            ex = _sub_get(h, sub, 'exch_stiffness')
            if ex is not None:
                ex = ex.to('J/m').magnitude if hasattr(ex, 'to') else np.asarray(ex)
                A_exch_tri[i, a, :] = np.broadcast_to(
                    np.atleast_1d(np.asarray(ex, dtype=float)), (3,))

    # Interlayer exchange: the (toward-top, toward-bottom) pair per layer and
    # sublattice. This repeats `LLB.get_directional_exchange_stiffnesses`'s
    # selection rule -- entry 0 of the triple where the layer meets a
    # different material above, entry 2 where it meets one below, entry 1
    # (bulk) otherwise -- rather than calling it, because that method reads
    # the structure's single scalar per layer and so cannot describe a
    # ferrimagnet's two sublattices. For S=1 it reproduces that method's
    # output exactly, which is the already-validated path.
    indices = np.asarray(structure.get_layer_vectors()[0])
    interfaces = np.r_[1, np.diff(indices), 1]
    interfaces[interfaces != 0] = -1
    sel_top = (interfaces + 1).astype(np.int16)[:-1]
    interfaces = np.r_[1, np.diff(indices), 1]
    interfaces[interfaces != 0] = 1
    sel_bot = (interfaces + 1).astype(np.int16)[1:]
    A_exch = np.zeros((N, S, 2))
    rows = np.arange(N)
    for a in range(S):
        A_exch[:, a, 0] = A_exch_tri[rows, a, sel_top]
        A_exch[:, a, 1] = A_exch_tri[rows, a, sel_bot]

    # The LLG-side inter-sublattice exchange FIELD constant, DERIVED from the
    # same J0_AB the mean field uses rather than asked for separately, so the
    # two can never be set inconsistently. Matching the Weiss field
    # k_B J0_AB m_b / mu_at to this term's (2 J_inter / m_sat) m_b gives the
    # expression below -- note it depends on the sublattice through
    # m_sat/mu_at (its atomic number density), which is why J_inter is
    # per-sublattice and not one scalar per site.
    J_inter = np.zeros((N, S))
    if S == 2:
        with np.errstate(divide='ignore', invalid='ignore'):
            J_inter = np.where(mu_at > 0.0,
                               m_sat * K_B * J0_AB[:, None] / (2.0 * mu_at),
                               0.0)

    p = dict(Tc=Tc, alpha=alpha, R=R, lam=lam, mu_at=mu_at, m_sat=m_sat,
             gamma=gamma, aniso=aniso, aniso_exp=aniso_exp,
             aniso_kind=aniso_kind, aniso_coeff=aniso_coeff,
             me_coeff=me_coeff, me_q=me_q, A_exch=A_exch,
             thickness=thickness, J_inter=J_inter, J0_AB=J0_AB, N=N, S=S)

    # The coupled two-sublattice mean-field table (LLB only). The kernel
    # takes ONE table for the whole stack, so every ferrimagnetic layer must
    # share the same (J0_AA, J0_BB, J0_AB) triple; a stack mixing DIFFERENT
    # ferrimagnets is rejected explicitly rather than silently having one of
    # them simulated with the other's equilibrium.
    if model == 'llb' and S == 2:
        live = m_sat[:, 1] > 0.0
        triples = {(round(Tc[i, 0], 9), round(Tc[i, 1], 9), round(J0_AB[i], 9))
                   for i in np.flatnonzero(live)}
        if len(triples) > 1:
            raise NotImplementedError(
                'all two-sublattice layers must share the same (curie_temp_A, '
                'curie_temp_B, exch_coupling_inter); found '
                f'{len(triples)} different combinations. The coupled '
                'mean-field equilibrium table is built once for the whole '
                'stack.')
        if triples:
            jaa, jbb, jab = triples.pop()
            p['coupled_tables'] = _kernel.build_coupled_equilibrium_table(jaa, jbb, jab)
    return p




class _NumbaMagnetization(Magnetization):
    """Shared machinery for :class:`LLGNumba` and :class:`LLBNumba`.

    Everything that is not the equation itself lives here -- reading the
    structure, choosing the time step, converting the initial magnetization,
    stepping the delay grid, converting back -- so the two solvers differ only
    in their kernel call and their step-size rule, and a fix to the plumbing
    lands in both at once. Both are driven exactly like the stock toolbox
    classes::

        llg = ud.LLGNumba(S, True)
        m   = llg.get_magnetization_map(delays, temp_map=tm, H_ext=H)

    and both accept the same `dt` / `safety` keywords on top of everything
    :class:`Magnetization` takes.
    """

    #: subclasses set this; selects which arrays `build_kernel_arrays` fills
    _MODEL = None
    #: label used in messages
    _NAME = 'numba magnetization'

    def __init__(self, S, force_recalc, **kwargs):
        self.dt = kwargs.pop('dt', None)
        self.safety = kwargs.pop('safety', 0.05)
        super().__init__(S, force_recalc, **kwargs)

    def _layer_arrays(self):
        return build_kernel_arrays(self.S, self._MODEL)

    # -- input handling ---------------------------------------------------
    def _init_cartesian(self, init_mag, p, J0_AB):
        """Initial magnetization as a cartesian (N, S, 3) array.

        Accepts, in increasing explicitness: a single [amplitude, phi, gamma]
        triple, one triple per sublattice ((S, 3)), one per layer ((N, 3)), or
        the full (N, S, 3). For a two-sublattice layer given only ONE triple,
        the second sublattice is initialised ANTIPARALLEL to the first
        wherever the inter-sublattice coupling is negative -- the
        ferrimagnetic ground state, and the only sensible reading of "one
        direction" for a material whose two sublattices oppose each other.
        Pass an explicit (S, 3) to override that.
        """
        N, S = p['N'], p['S']
        init_mag = np.asarray(init_mag, dtype=float)
        if init_mag.shape == (3,):
            polar = np.tile(init_mag, (N, S, 1))
            if S == 2:
                flip = J0_AB < 0.0
                # antiparallel = same amplitude, direction negated; done in
                # cartesian below, so mark it and handle after conversion
                cart = convert_polar_to_cartesian(polar.reshape(-1, 3))
                cart = cart.reshape(N, S, 3)
                cart[flip, 1, :] *= -1.0
                return np.ascontiguousarray(cart)
        elif init_mag.shape == (S, 3) and S != N:
            polar = np.tile(init_mag, (N, 1, 1))
        elif init_mag.shape == (N, 3) and S != N:
            polar = np.repeat(init_mag[:, None, :], S, axis=1)
        elif init_mag.shape == (N, S, 3):
            polar = init_mag
        elif init_mag.shape == (N, 3) and S == N:
            # (N, 3) and (S, 3) are the SAME shape here, so "one triple per
            # layer" and "one per sublattice" are indistinguishable. Refused
            # rather than guessed: silently picking one reading would give a
            # physically different initial state with no warning.
            raise ValueError(
                f'init_mag has shape {init_mag.shape}, but this structure has '
                f'N = {N} layers AND S = {S} sublattices, so that shape is '
                'ambiguous (per-layer or per-sublattice?). Pass the explicit '
                f'({N}, {S}, 3) form to disambiguate.')
        else:
            raise ValueError(
                f'init_mag has shape {init_mag.shape}; expected (3,), '
                f'({S}, 3), ({N}, 3) or ({N}, {S}, 3) '
                '[amplitude, phi, gamma] in radians.')
        cart = convert_polar_to_cartesian(polar.reshape(-1, 3)).reshape(N, S, 3)
        return np.ascontiguousarray(cart)

    def _temp_arrays(self, kwargs, N, S, need_two):
        temp_map = np.asarray(kwargs.get('temp_map'), dtype=float)
        if need_two:
            if temp_map.ndim != 3 or temp_map.shape[2] < 2:
                raise ValueError(
                    f'{self._NAME} needs a temp_map of shape (M, N, K>=2): the '
                    'M3TM rate is driven by the electron temperature (column '
                    '0) and the phonon temperature (column 1). A '
                    'single-subsystem map cannot supply both.')
            te, tp = temp_map[..., 0], temp_map[..., 1]
        else:
            te = temp_map[..., 0] if temp_map.ndim == 3 else temp_map
            tp = te
        # (M, N) -> (M, N, S): every sublattice at a site sees the same lattice
        # temperature; the heat solver has no sublattice resolution.
        te = np.ascontiguousarray(np.repeat(te[:, :, None], S, axis=2))
        tp = np.ascontiguousarray(np.repeat(tp[:, :, None], S, axis=2))
        return te, tp

    def _strain_array(self, kwargs, n_delays, N):
        strain = kwargs.get('strain_map')
        if strain is None:
            return np.zeros((n_delays, N))
        strain = np.asarray(strain, dtype=float)
        if strain.shape != (n_delays, N):
            raise ValueError(f'strain_map has shape {strain.shape}; '
                             f'expected ({n_delays}, {N}).')
        return np.ascontiguousarray(strain)

    # -- the kernel's parameter bundle ------------------------------------
    def _bundle(self, p):
        """The per-layer material arrays, in the order the kernel unpacks.

        One tuple rather than twenty-two positional arguments. The union of
        both models' parameters travels together and each right-hand side
        reads the ones it uses -- `alpha`/`R` for LLG, `lam`/`mu_at` for LLB
        -- which is what lets a single RK4 driver step either of them.
        """
        return (p['gamma'], p['Tc'], p['aniso'], p['aniso_exp'],
                p['aniso_kind'], p['aniso_coeff'], p['m_sat'], p['A_exch'],
                p['thickness'], p['J_inter'], p['me_coeff'], p['me_q'],
                p['alpha'], p['R'], p['lam'], p['mu_at'], p['J0_AB'])

    # -- the delay loop ---------------------------------------------------
    def _integrate(self, m, delays, dt, step):
        """Walk the delay grid, calling `step(m, n_steps, dt, t_now)`."""
        N, S = m.shape[0], m.shape[1]
        out = np.zeros((len(delays), N, S, 3))
        t_act = delays[0]
        with progress(len(delays), '_magnetization_map_',
                      self.progress_bar) as on_step:
            for k in range(len(delays)):
                n_steps = int((delays[k] - t_act) / dt)
                if n_steps > 0:
                    step(m, n_steps, dt, t_act)
                    t_act += n_steps * dt
                rem = delays[k] - t_act
                if rem > 1e-21:
                    step(m, 1, rem, t_act)
                    t_act = delays[k]
                out[k] = m
                if on_step is not None:
                    on_step()
        if not np.all(np.isfinite(out)):
            raise FloatingPointError(
                f'the {self._NAME} integration diverged at dt = '
                f'{dt*1e15:.2f} fs. Lower `safety` (default 0.05) or pass a '
                'smaller `dt`.')
        return out

    def _finish(self, out, S, t1):
        """Cartesian (M, N, S, 3) -> polar, squeezing the sublattice axis away
        for ordinary single-sublattice magnets so the returned shape stays
        (M, N, 3) exactly as before this class grew sublattice support."""
        if S == 1:
            out = out[:, :, 0, :]
        self.disp_message('Elapsed time for _{:s}_: {:f} s'.format(
            self._MODEL.upper(), time()-t1))
        return convert_cartesian_to_polar(out)


class LLGNumba(_NumbaMagnetization):
    """LLG on a Numba RK4 kernel: direction from LLG, magnitude from a model.

    LLG conserves ``|m|`` -- both of its terms are cross products with ``m``,
    so neither can change the length. Demagnetization therefore has to be
    supplied, and ``magnitude`` is the choice of how:

    ``'m3tm'``
        Koopmans' rate equation, driven by the electron and phonon
        temperatures. This is the historical behaviour and the default.
    ``'3tm'``
        Adiabatic to a real spin bath: ``|m|`` is held at ``m_e(T_s)``, the
        mean-field equilibrium at the spin temperature, while LLG evolves the
        direction. Needs a ``temp_map`` whose column 2 is that spin
        temperature -- declare a real spin bath in the material file and the
        heat solver produces it as an ordinary third subsystem.
    ``None``
        Bare LLG. ``|m|`` is conserved to integration error, which is the
        right choice for pure precession and the cleanest thing to test
        against.

    For the other route -- longitudinal relaxation as part of the equation of
    motion rather than bolted on -- use :class:`LLBNumba`.

    ONE INTEGRATION RULE. If this class applies the M3TM rate, the *heat*
    structure must not also carry an M3TM subsystem, or ``m`` is computed
    twice from the same rate law by two solvers that will not agree. Heat-side
    M3TM gives a scalar ``m`` coupled to the baths; this gives a vector. Pick
    one.

    Args:
        S (Structure): sample structure.
        force_recalc (bool): force recalculation of results.

    Keyword Args:
        magnitude (str or None): ``'m3tm'`` (default), ``'3tm'`` or ``None``.
        dt (float): fixed time step [s]. Default None, which picks the step
            from the precession frequency and the M3TM rate.
        safety (float): fraction of the stability limit used when ``dt`` is
            chosen automatically. Default 0.05.

        plus every keyword :class:`Magnetization` accepts.
    """

    _MODEL = 'llg'
    _NAME = 'LLG'
    _MAGNITUDE_MODES = {'m3tm': _kernel.LONG_M3TM, '3tm': _kernel.LONG_3TM,
                        None: _kernel.LONG_NONE, 'none': _kernel.LONG_NONE}

    def __init__(self, S, force_recalc, **kwargs):
        mode = kwargs.pop('magnitude', 'm3tm')
        key = mode.lower() if isinstance(mode, str) else mode
        if key not in self._MAGNITUDE_MODES:
            raise ValueError(
                f"magnitude={mode!r} is not a demagnetization model; expected "
                f"'m3tm', '3tm' or None")
        self.magnitude = key
        self._long_mode = self._MAGNITUDE_MODES[key]
        super().__init__(S, force_recalc, **kwargs)

    def get_hash(self, **kwargs):
        """The magnitude model changes the answer, so it changes the key."""
        return super().get_hash(magnitude=str(self.magnitude), **kwargs)

    def _drive_temps(self, kwargs, N, S):
        """The two temperature arrays the kernel steps with.

        Which columns of `temp_map` are read depends on what drives the
        magnitude, so it is decided here rather than assumed:

        ``'m3tm'``  electrons and phonons -- Koopmans' rate needs both.
        ``'3tm'``   the SPIN temperature, column 2, in both slots. This is a
                    real bath with its own heat capacity, not the M3TM's
                    magnetization-in-a-temperature-slot; asking for it when
                    the sample has no spin subsystem is an error rather than
                    a silent fallback to the electron temperature, which
                    would quietly answer a different question.
        ``None``    nothing reads them; the electron column is passed twice.
        """
        if self.magnitude == '3tm':
            temp_map = np.asarray(kwargs.get('temp_map'), dtype=float)
            if temp_map.ndim != 3 or temp_map.shape[2] < 3:
                raise ValueError(
                    "magnitude='3tm' needs a temp_map of shape (M, N, K>=3) "
                    "whose column 2 is a real SPIN TEMPERATURE. Declare a "
                    "spin bath on the magnetic material -- a heat capacity, "
                    "zero conductivity and a coupling to the electrons -- and "
                    "the heat solver returns it as an ordinary third "
                    "subsystem. A two-column map cannot supply one.")
            ts = temp_map[..., 2]
            ts = np.ascontiguousarray(np.repeat(ts[:, :, None], S, axis=2))
            return ts, ts
        return self._temp_arrays(kwargs, N, S,
                                 need_two=(self.magnitude == 'm3tm'))

    def __str__(self):
        return 'Numba LLG with Koopmans M3TM longitudinal term\n' + super().__str__()

    def calc_magnetization_map(self, delays, **kwargs):
        """Integrate LLG + M3TM over the delay grid.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs:
                - *temp_map (ndarray[float])* - (M, N, K>=2); column 0 is the
                  electron and column 1 the phonon temperature.
                - *H_ext (ndarray[float])* - external field [T], 3 components.
                - *strain_map (ndarray[float])* - eta_zz, (M, N); drives the
                  magnetoelastic field for layers that set
                  ``mag_elastic_coupling``.
                - *init_mag (ndarray[float])* - see
                  :meth:`_NumbaMagnetization._init_cartesian`.

        Returns:
            magnetization_map (ndarray[float]): (M, N, 3) polar
            [amplitude, phi, gamma], or (M, N, S, 3) for multi-sublattice
            structures.
        """
        t1 = time()
        delays = np.asarray(
            delays.to_base_units().magnitude if hasattr(delays, 'to_base_units')
            else delays, dtype=float)
        p = self._layer_arrays()
        N, S = p['N'], p['S']

        H_ext = np.asarray(kwargs.get('H_ext', np.zeros(3)), dtype=float)
        temp_e, temp_p = self._drive_temps(kwargs, N, S)
        eta = self._strain_array(kwargs, len(delays), N)
        m = self._init_cartesian(kwargs.get('init_mag', np.array([1.0, 0.0, 0.0])),
                                 p, p['J0_AB'])

        dt = self.dt
        if dt is None:
            # Two independent clocks: precession, and the M3TM longitudinal
            # rate. Whichever is faster sets the step -- taking only the first
            # is how this solver once reported a magnetization ABOVE its
            # starting value, which the M3TM cannot produce.
            dt_prec = _kernel.max_step(H_ext, p['aniso'], p['m_sat'],
                                       p['A_exch'], p['thickness'],
                                       safety=self.safety, gamma=p['gamma'],
                                       J_inter=p['J_inter'],
                                       aniso_coeff=p['aniso_coeff'])
            dt_long = _kernel.max_step_longitudinal(
                p['R'], p['Tc'], temp_e, temp_p, safety=self.safety)
            dt = min(dt_prec, dt_long)
            if not np.isfinite(dt):
                dt = (delays[-1] - delays[0]) / max(len(delays), 2) / 10
            which = 'precession' if dt_prec <= dt_long else 'M3TM rate'
            self.disp_message(
                f'LLG time step: {dt*1e15:.2f} fs, set by the {which} '
                f'(precession {dt_prec*1e15:.0f} fs, longitudinal '
                f'{dt_long*1e15:.0f} fs); '
                f'{(delays[-1]-delays[0])/dt:.3g} steps')
        else:
            self.disp_message(f'LLG time step: {dt*1e15:.2f} fs (given) '
                              f'({(delays[-1]-delays[0])/dt:.3g} steps)')

        mat = self._bundle(p)
        tabs = (_kernel.T_REDUCED_TABLE, _kernel.ME_REDUCED_TABLE,
                _kernel.ME2_REDUCED_TABLE,
                np.zeros(1), np.zeros(1), np.zeros(1))   # no coupled tables

        def step(mm, n_steps, step_dt, t_now):
            _kernel.run_spin(_kernel.LLG, self._long_mode, mm, n_steps,
                             step_dt, t_now, delays, temp_e, temp_p, eta,
                             H_ext, mat, tabs)

        out = self._integrate(m, delays, dt, step)
        return self._finish(out, S, t1)


class LLBNumba(_NumbaMagnetization):
    """LLB (mean-field longitudinal relaxation) on a Numba RK4 kernel.

    The other route to demagnetization: LLG's transverse dynamics plus a
    LONGITUDINAL term relaxing ``|m|`` toward the mean-field equilibrium
    ``m_e(T)``, rather than :class:`LLGNumba`'s bolted-on M3TM rate. Reuses
    the ``Layer`` properties upstream :class:`LLB` already reads (``lamda``,
    ``mag_moment``), so no new material parameters are needed for the
    ordinary single-sublattice case.

    Args:
        S (Structure): sample structure.
        force_recalc (bool): force recalculation of results.

    Keyword Args:
        dt (float): fixed time step [s]. Default None, which picks the step
            from :func:`fast.magnetization.max_step_llb`.
        safety (float): fraction of the stability limit used when ``dt`` is
            chosen automatically. Default 0.05.

        plus every keyword :class:`Magnetization` accepts.
    """

    _MODEL = 'llb'
    _NAME = 'LLB'

    def __str__(self):
        return 'Numba LLB (mean-field longitudinal relaxation)\n' + super().__str__()

    def calc_magnetization_map(self, delays, **kwargs):
        """Integrate LLB over the delay grid.

        Args:
            delays (ndarray[Quantity]): delays range of simulation [s].
            **kwargs:
                - *temp_map (ndarray[float])* - (M, N) or (M, N, K>=1). Only
                  ONE temperature drives LLB's longitudinal relaxation; column
                  0 is used if a multi-column map is passed.
                - *H_ext (ndarray[float])* - external field [T], 3 components.
                - *strain_map (ndarray[float])* - eta_zz, (M, N).
                - *init_mag (ndarray[float])* - see
                  :meth:`_NumbaMagnetization._init_cartesian`.

        Returns:
            magnetization_map (ndarray[float]): (M, N, 3) polar
            [amplitude, phi, gamma], or (M, N, S, 3) for multi-sublattice
            structures.
        """
        t1 = time()
        delays = np.asarray(
            delays.to_base_units().magnitude if hasattr(delays, 'to_base_units')
            else delays, dtype=float)
        p = self._layer_arrays()
        N, S = p['N'], p['S']

        H_ext = np.asarray(kwargs.get('H_ext', np.zeros(3)), dtype=float)
        temp, _ = self._temp_arrays(kwargs, N, S, need_two=False)
        eta = self._strain_array(kwargs, len(delays), N)
        m = self._init_cartesian(kwargs.get('init_mag', np.array([1.0, 0.0, 0.0])),
                                 p, p['J0_AB'])

        # Coupled two-sublattice tables when S=2; harmless single-sublattice
        # stand-ins otherwise (the kernel never reads them at S=1, but its
        # signature is fixed, so real arrays of the right dtype must be
        # passed).
        if 'coupled_tables' in p:
            Tc_tab, mA_tab, mB_tab = p['coupled_tables']
        else:
            Tc_tab = _kernel.T_REDUCED_TABLE
            mA_tab = mB_tab = _kernel.ME_REDUCED_TABLE

        dt = self.dt
        if dt is None:
            mag0 = np.linalg.norm(m, axis=2).reshape(-1)
            dt = _kernel.max_step_llb(temp, p['Tc'], p['lam'], p['mu_at'],
                                      p['m_sat'], mag0, gamma=p['gamma'],
                                      safety=self.safety)
            if not np.isfinite(dt):
                dt = (delays[-1] - delays[0]) / max(len(delays), 2) / 10
            self.disp_message(
                f'LLB time step: {dt*1e15:.2f} fs (precession and '
                f'longitudinal relaxation, worst case over the trajectory); '
                f'{(delays[-1]-delays[0])/dt:.3g} steps')
        else:
            self.disp_message(f'LLB time step: {dt*1e15:.2f} fs (given) '
                              f'({(delays[-1]-delays[0])/dt:.3g} steps)')

        mat = self._bundle(p)
        tabs = (_kernel.T_REDUCED_TABLE, _kernel.ME_REDUCED_TABLE,
                _kernel.ME2_REDUCED_TABLE, Tc_tab, mA_tab, mB_tab)

        def step(mm, n_steps, step_dt, t_now):
            _kernel.run_spin(_kernel.LLB, _kernel.LONG_NONE, mm, n_steps,
                             step_dt, t_now, delays, temp, temp, eta,
                             H_ext, mat, tabs)

        out = self._integrate(m, delays, dt, step)
        return self._finish(out, S, t1)
