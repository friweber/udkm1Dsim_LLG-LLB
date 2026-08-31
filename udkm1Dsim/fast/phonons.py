# Numba solver for the coherent acoustic response of a linear mass-spring
# chain -- the picosecond-acoustics counterpart of heat_solver.py.
#
# Same equation of motion udkm1Dsim's PhononNum integrates with Radau
# (Schick et al., Comput. Phys. Commun. 185, 651 (2014)):
#
#     m_i xdd_i = k_i (x_{i+1} - x_i) - k_{i-1} (x_i - x_{i-1})
#                 + m_i gamma_i xd_i
#                 + F_i^heat(t)
#
# with x_i the shift of layer i from its equilibrium position, k_i the spring
# between layers i and i+1 (k_{-1} = 0: free surface), gamma_i the phonon
# damping and F^heat the thermal stress, precomputed from the temperature map
# as spacer sticks. The observable is the strain,
#
#     eta_i = (x_{i+1} - x_i) / d_i.
#
# WHY AN EXPLICIT INTEGRATOR HERE, WHEN THE HEAT SOLVER IS IMPLICIT.
# Diffusion is stiff -- its fastest mode is set by the grid, which is why
# heat_solver.py pays for implicit steps. A wave equation is not: the fastest
# mode is the zone-boundary phonon, omega_max = 2 sqrt(k/m) = 2 v_s / d, and
# the CFL limit dt < 2/omega_max = d / v_s is a real physical time (~40 fs for
# a 0.2 nm cell at 5 nm/ps), not a discretisation artefact. Refining the grid
# refines the physics with it. So the right integrator is an explicit
# symplectic one, and the velocity-Verlet predictor-corrector below costs two
# force evaluations per step with no linear solve at all.
#
# THE PERFECTLY MATCHED LAYER
# ---------------------------
# A finite chain reflects: a strain pulse launched at the surface travels
# down, hits the last layer and comes back. The usual fix is to make the
# substrate long enough that the echo arrives after the last delay -- for
# 100 ps at 10 nm/ps that is a micron of substrate whose only job is to be in
# the way, and it dominates the cell count and hence the runtime.
#
# The alternative is to absorb the pulse instead of outrunning it. Chern's
# discrete perfectly matched layer (https://mathweb.ucsd.edu/~b3tran/cgm/Chern_PML_2019.pdf)
# does this by analytically continuing the chain into complex coordinates,
# implemented as two auxiliary fields Phi, Psi living on the absorbing cells:
#
#     xdd_i   += omega_0 (sigma_i Psi_{i+1} - sigma_{i-1} Phi_{i-1})
#     Phid_i   = -1/2 (sigma_{i-1} Phi_{i-1} + sigma_i Phi_i)
#                -1/2 omega_0 (x_{i+1} - x_{i-1})
#     Psid_i   = -1/2 (sigma_{i-1} Psi_i + sigma_i Psi_{i+1})
#                -1/2 omega_0 (x_{i+1} - x_{i-1})
#
# sigma is zero in the physical sample and constant in the absorber, and
# omega_0 = sqrt(<k/m>) is the absorber's characteristic frequency. Being
# matched, it needs no tapering ramp: a constant sigma over a few tens of
# cells already reflects at the per-mille level, which is what makes it worth
# using rather than a damped tail.
#
# Here the absorber is BUILT BY EXTENDING the sample: `build_pml` appends
# n_pml further cells of whatever material the sample ends in, carrying that
# material's mass, spring constant and thickness but no thermal stress. The
# physical substrate can then be cut back to whatever the HEAT problem needs
# (see the caveat in the module docstring of the demo script -- a PML absorbs
# sound, not heat, and shortening the substrate too far silently changes the
# temperature).

import numpy as np
from numba import njit


def build_pml(masses, spring_consts, thicknesses, n_pml, strength=1.0):
    """Extend a chain with an absorbing tail of its own last material.

    Returns (masses, spring_consts, thicknesses, sigma, omega_0, n_phys) with
    the first three extended by n_pml cells and sigma zero on the physical
    part. n_phys is the original length, so results can be cut back with
    `arr[:, :n_phys]`.

    strength is sigma in units of omega_0; 1.0 is Chern's default and needs no
    spatial ramp because the layer is matched rather than merely lossy.
    """
    masses = np.asarray(masses, dtype=float)
    spring_consts = np.asarray(spring_consts, dtype=float)
    thicknesses = np.asarray(thicknesses, dtype=float)
    n_phys = len(masses)
    if n_pml <= 0:
        return (masses, spring_consts, thicknesses,
                np.zeros(n_phys), 0.0, n_phys)

    k1 = spring_consts[:, 0] if spring_consts.ndim > 1 else spring_consts
    m_pml, k_pml, d_pml = masses[-1], k1[-1], thicknesses[-1]
    omega_0 = float(np.sqrt(k_pml / m_pml))

    masses = np.concatenate([masses, np.full(n_pml, m_pml)])
    thicknesses = np.concatenate([thicknesses, np.full(n_pml, d_pml)])
    if spring_consts.ndim > 1:
        tail = np.tile(spring_consts[-1], (n_pml, 1))
        spring_consts = np.vstack([spring_consts, tail])
    else:
        spring_consts = np.concatenate([spring_consts, np.full(n_pml, k_pml)])

    sigma = np.zeros(n_phys + n_pml)
    sigma[n_phys:] = strength * omega_0
    return masses, spring_consts, thicknesses, sigma, omega_0, n_phys


@njit(fastmath=True, cache=True)
def _accel(x, v, k, m, damping, F_heat, sigma, omega_0, Phi, Psi, acc,
           dPhi, dPsi, use_pml):
    """Acceleration and auxiliary-field rates for the whole chain.

    Spring force uses k[i] between cells i and i+1, with a free surface at
    both ends (k[-1] = 0 by construction of the loop bounds).
    """
    n = len(x)
    for i in range(n):
        f = F_heat[i] + m[i] * damping[i] * v[i]
        if i < n - 1:
            f += k[i] * (x[i + 1] - x[i])
        if i > 0:
            f -= k[i - 1] * (x[i] - x[i - 1])
        acc[i] = f / m[i]

    if not use_pml:
        return

    for i in range(n):
        # Chern's Eqs. 4a-4c; the last cell reuses its own neighbour, which
        # is the closed form of the one-sided difference at the chain end.
        ip = i + 1 if i < n - 1 else i
        im = i - 1 if i > 0 else 0
        s_i = sigma[i]
        s_m = sigma[im]
        acc[i] += omega_0 * (s_i * Psi[ip] - s_m * Phi[im])
        grad = x[ip] - x[im]
        dPhi[i] = -0.5 * (s_m * Phi[im] + s_i * Phi[i]) - 0.5 * omega_0 * grad
        dPsi[i] = -0.5 * (s_m * Psi[i] + s_i * Psi[ip]) - 0.5 * omega_0 * grad


@njit(fastmath=True, cache=True)
def run_strain(x, v, Phi, Psi, steps, dt, t_start, k, m, damping,
               F_heat, delays, sigma, omega_0, use_pml):
    """Velocity-Verlet predictor-corrector over `steps` steps, in place.

    F_heat is (n, n_delays); the column in force at time t is the one for the
    largest delay <= t, matching how the toolbox's finderb indexes it, so both
    solvers see the identical piecewise-constant thermal stress.
    """
    n = len(x)
    acc = np.zeros(n)
    acc_new = np.zeros(n)
    dPhi = np.zeros(n)
    dPsi = np.zeros(n)
    dPhi_new = np.zeros(n)
    dPsi_new = np.zeros(n)
    Fh = np.zeros(n)
    Phi_half = np.zeros(n)
    Psi_half = np.zeros(n)
    n_delays = len(delays)

    idx = 0
    t = t_start
    while idx < n_delays - 1 and delays[idx + 1] <= t:
        idx += 1
    for i in range(n):
        Fh[i] = F_heat[i, idx]
    _accel(x, v, k, m, damping, Fh, sigma, omega_0, Phi, Psi, acc,
           dPhi, dPsi, use_pml)

    for _ in range(steps):
        for i in range(n):
            x[i] += v[i] * dt + 0.5 * acc[i] * dt * dt
        if use_pml:
            for i in range(n):
                Phi_half[i] = Phi[i] + 0.5 * dPhi[i] * dt
                Psi_half[i] = Psi[i] + 0.5 * dPsi[i] * dt

        t += dt
        while idx < n_delays - 1 and delays[idx + 1] <= t:
            idx += 1
        for i in range(n):
            Fh[i] = F_heat[i, idx]

        _accel(x, v, k, m, damping, Fh, sigma, omega_0, Phi_half, Psi_half,
               acc_new, dPhi_new, dPsi_new, use_pml)

        for i in range(n):
            v[i] += 0.5 * (acc[i] + acc_new[i]) * dt
            acc[i] = acc_new[i]
        if use_pml:
            for i in range(n):
                Phi[i] += 0.5 * (dPhi[i] + dPhi_new[i]) * dt
                Psi[i] += 0.5 * (dPsi[i] + dPsi_new[i]) * dt
                dPhi[i] = dPhi_new[i]
                dPsi[i] = dPsi_new[i]
    return x, v


def cfl_step(spring_consts, masses, safety=0.05):
    """Largest stable explicit step, times a safety factor.

    Velocity Verlet is stable for dt < 2/omega_max. For a UNIFORM chain
    omega_max = 2 sqrt(k/m), the zone-boundary phonon -- but a real sample is
    not uniform, and a light cell between two stiff springs rings faster than
    that formula admits. The rigorous bound is Gershgorin's on the dynamical
    matrix, whose row i has diagonal (k_i + k_{i-1})/m_i and off-diagonals
    summing to the same value:

        omega_max^2 <= 2 max_i (k_i + k_{i-1}) / m_i

    which reduces to 2 sqrt(k/m) * ... = 2 sqrt(k/m) for the uniform case.
    Using the uniform formula on a heterogeneous stack underestimates
    omega_max and the integration goes unstable at step sizes that look safe.

    safety is set by ACCURACY, not stability: measured against a converged
    toolbox solve on a Ni/glass stack, safety = 0.2 gives 1.5 % RMS strain
    error, 0.05 gives 0.56 % and 0.02 gives 0.10 %. The default 0.05 is the
    knee. Values above ~0.25 are not reliable on heterogeneous stacks and
    get_strain_map raises if the result comes back non-finite.
    """
    k1 = np.asarray(spring_consts[:, 0] if np.ndim(spring_consts) > 1
                    else spring_consts, dtype=float)
    m = np.asarray(masses, dtype=float)
    k_left = np.concatenate(([0.0], k1[:-1]))      # free surface at the top
    k_right = np.concatenate((k1[:-1], [0.0]))     # free surface at the bottom
    omega_max = np.sqrt(2.0 * np.max((k_left + k_right) / m))
    return safety * 2.0 / omega_max
