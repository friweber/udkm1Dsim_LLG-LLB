# Numba dynamical X-ray reflectivity for a strained multilayer.
#
# udkm1Dsim's XrayDyn builds one 2x2 reflection-transmission matrix per unit
# cell, from Cromer-Mann form factors, the polarization factor and the
# Debye-Waller factor, and multiplies them down the stack:
#
#     RT = prod_i RTM[layer_i][strain_i],   R = |RT[0,1] / RT[1,1]|^2
#
# THE SPLIT THIS MODULE MAKES. Those per-cell matrices depend on the layer
# and on its strain, but NOT on the delay -- so the toolbox already
# precomputes them once for a reduced grid of strain values
# (`get_all_ref_trans_matrices` over `get_reduced_strains_per_unique_layer`).
# That part is cheap and is pure physics, so it is reused verbatim. What is
# expensive is the product itself, which runs
#
#     n_delays x n_qz x n_cells
#
# times -- for the superlattice of Section 8 that is 200 x 900 x 1300 = 2.3e8
# complex 2x2 multiplications, and it is a Python loop over delays in the
# toolbox. That loop is what this module replaces, parallelised over q_z.
#
# Nothing here knows any X-ray physics: hand it the toolbox's own RTM and it
# returns the toolbox's own answer, faster. That is deliberate -- it is the
# same division of labour as reusing the toolbox's absorption profile for the
# heat and its thermal-expansion sticks for the phonons, and it means a
# disagreement can only ever be a bug in the product loop, not in the physics.

import numpy as np
from numba import njit, prange


def pack_rtm(RTM, strain_vectors, energy_index=0):
    """Flatten the toolbox's nested RTM list into contiguous arrays.

    RTM is list[unique layer] of list[strain] of (n_energy, n_qz, 2, 2).
    Returns (rtm, sv) with

        rtm  (n_unique, n_strain, n_qz, 2, 2)  complex128
        sv   (n_unique, n_strain)              float64, ascending

    Every unique layer must carry the same number of strain samples, which is
    what `get_reduced_strains_per_unique_layer(strain_map, N=...)` produces.
    """
    n_unique = len(RTM)
    n_strain = len(RTM[0])
    if any(len(r) != n_strain for r in RTM):
        raise ValueError('every unique layer needs the same number of strain '
                         'samples; use get_reduced_strains_per_unique_layer')
    probe = np.asarray(RTM[0][0])
    n_qz = probe.shape[-3]
    rtm = np.empty((n_unique, n_strain, n_qz, 2, 2), dtype=np.complex128)
    for i in range(n_unique):
        for j in range(n_strain):
            rtm[i, j] = np.asarray(RTM[i][j])[energy_index]
    sv = np.ascontiguousarray(
        np.array([np.asarray(s, dtype=float) for s in strain_vectors]))
    return rtm, sv


@njit(cache=True, inline='always')
def _find_strain(sv_row, key):
    """Index of the largest strain sample <= key, clamped to the ends.

    Matches udkm1Dsim's `finderb`, so both routes pick the same precomputed
    matrix and any difference is in the product, not in the lookup.
    """
    n = len(sv_row)
    if key <= sv_row[0]:
        return 0
    if key >= sv_row[n - 1]:
        return n - 1
    lo, hi = 0, n - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if sv_row[mid] <= key:
            lo = mid
        else:
            hi = mid
    return lo


@njit(parallel=True, fastmath=False, cache=True)
def reflectivity(uc_indices, strain_map, sv, rtm):
    """R(delay, q_z) for a strained stack.

    uc_indices  (n_cells,)            which unique layer each cell is
    strain_map  (n_delays, n_cells)   strain per cell per delay
    sv, rtm     from pack_rtm

    fastmath is off on purpose: the stack product is a long chain of complex
    multiplications whose result is taken as a ratio of two nearly-equal
    numbers, and reassociation there costs real digits.
    """
    n_delays, n_cells = strain_map.shape
    n_qz = rtm.shape[2]
    R = np.empty((n_delays, n_qz))

    for q in prange(n_qz):
        for d in range(n_delays):
            # RT = identity
            m00 = 1.0 + 0.0j
            m01 = 0.0 + 0.0j
            m10 = 0.0 + 0.0j
            m11 = 1.0 + 0.0j
            for i in range(n_cells):
                u = uc_indices[i]
                s = _find_strain(sv[u], strain_map[d, i])
                a00 = rtm[u, s, q, 0, 0]
                a01 = rtm[u, s, q, 0, 1]
                a10 = rtm[u, s, q, 1, 0]
                a11 = rtm[u, s, q, 1, 1]
                # RT <- RT @ A, in the toolbox's order (m_times_n(RT, temp))
                n00 = m00 * a00 + m01 * a10
                n01 = m00 * a01 + m01 * a11
                n10 = m10 * a00 + m11 * a10
                n11 = m10 * a01 + m11 * a11
                m00, m01, m10, m11 = n00, n01, n10, n11
            r = m01 / m11
            R[d, q] = r.real * r.real + r.imag * r.imag
    return R


def convolve_qz(R, qz, fwhm):
    """Gaussian instrument function along q_z, applied to every delay.

    The toolbox does this one delay at a time through `conv_with_function`;
    here it is a single FFT convolution over the whole map. Same kernel,
    normalised to unit area on the given grid.
    """
    qz = np.asarray(qz, dtype=float)
    dq = qz[1] - qz[0]
    sigma = fwhm / 2.3548200450309493
    half = qz.size // 2
    x = (np.arange(qz.size) - half) * dq
    k = np.exp(-0.5 * (x / sigma) ** 2)
    k /= k.sum()
    # The kernel has to be centred on sample 0 of the PADDED array, not of the
    # unpadded one: rolling first and zero-padding afterwards leaves the
    # negative-lag half sitting in the middle of the buffer instead of wrapped
    # around to the end, which both displaces and truncates the result.
    n = int(2 ** np.ceil(np.log2(qz.size * 2)))
    k_pad = np.zeros(n)
    k_pad[:qz.size] = k
    K = np.fft.rfft(np.roll(k_pad, -half), n=n)
    out = np.fft.irfft(np.fft.rfft(np.atleast_2d(R), n=n, axis=-1) * K,
                       n=n, axis=-1)[..., :qz.size]
    return out.reshape(np.shape(R))
