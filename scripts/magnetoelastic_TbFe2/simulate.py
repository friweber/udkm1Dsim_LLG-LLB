"""TbFe2(110)/Nb/Al2O3: one-way (strain -> m) vs. two-way magnetoelastic coupling.

Parameters from the compendium of Walz et al. (2025) / Suhl (1998), simplified:
- effective in-plane easy axis x || [-110] plus thin-film shape anisotropy instead
  of the cubic K1, K2 of TbFe2,
- constant magnetization norm (LLG), no interlayer exchange (independent macrospins
  per 2 nm layer, coupled only through the lattice),
- magnetoelastic field of Walz Eq. (3): F = b2/(2 sqrt 2) eta_zz (m_z^2 - m_x^2).
"""
import sys
import time

import numpy as np

import udkm1Dsim as ud

u = ud.u
OUT = sys.argv[1] if len(sys.argv) > 1 else 'tbfe2_results.npz'

# ---------------------------------------------------------------- parameters
Ms = 8.0e5            # A/m = J/T/m^3
mu0 = 4e-7*np.pi
b2 = -140e6           # J/m^3
K_x = 4.0e5           # effective in-plane anisotropy [J/m^3]
K_z = -mu0*Ms**2/2    # shape anisotropy of the film
H_ext = np.r_[0, 0, 1.3]  # T, out of plane
coupling = np.array([[-b2, 0.0, b2]])/(2*np.sqrt(2))
d_probe = 18e-9
F_abs = 2.0           # absorbed fluence [mJ/cm^2], ~0.45 % surface strain
dz = 2                # layer thickness [nm]


def make(id, rho, v, cp, kappa, alpha, magnetic=False, thickness=dz, pen=np.inf,
         N=1.0, Q=0.0):
    props = dict(heat_capacity=cp*u.J/u.kg/u.K, therm_cond=kappa*u.W/u.m/u.K,
                 lin_therm_exp=alpha, sound_vel=v*u.nm/u.ps,
                 opt_pen_depth=pen*u.nm, phonon_viscosity=0*u.Pa*u.s,
                 opt_ref_index=N, voigt_constant=Q)
    if magnetic:
        props.update(eff_spin=np.inf, curie_temp=700*u.K, lamda=0.05,
                     mag_moment=1*u.bohr_magneton, aniso_exponent=2,
                     anisotropy=[K_x, 0, K_z]*u.J/u.m**3, exch_stiffness=0*u.J/u.m,
                     mag_saturation=Ms*u.J/u.T/u.m**3, gilbert_damping=0.1,
                     magnetoelastic_coupling=coupling*u.J/u.m**3)
    atom = ud.Atom('Fe', mag_amplitude=1 if magnetic else 0)
    return ud.AmorphousLayer(id, id, thickness=thickness*u.nm, density=rho*u.kg/u.m**3,
                             atom=atom, **props)


# optical constants at the 400 nm probe: N = n + ik and the Voigt constant Q
TbFe2 = make('TbFe2', 9060, 3.94, 330, 10.5, 22e-6, magnetic=True, pen=18,
             N=2.75 + 2.90j, Q=0.006 - 0.011j)
Nb = make('Nb', 8570, 5.10, 265, 53.7, 7.3e-6, pen=18, N=2.0 + 3.0j)
sapphire = make('Al2O3', 3980, 11.10, 775, 40.0, 5.4e-6, thickness=4, N=1.79)

S = ud.Structure('TbFe2(110)/Nb/Al2O3')
S.add_sub_structure(TbFe2, 450//dz)
S.add_sub_structure(Nb, 50//dz)
S.add_sub_structure(sapphire, 750)
L = S.get_number_of_layers()
n_mag = 450//dz
z = S.get_distances_of_layers(False)[1]  # centers [m]

delays = np.r_[-10:400:0.25]*u.ps
ALPHAS = (0.1, 0.5, 2.0)
t = delays.to('ps').magnitude

# ---------------------------------------------------------------- heat
h = ud.Heat(S, True, save_data=False, disp_messages=False, progress_bar=False)
h.excitation = {'fluence': [F_abs]*u.mJ/u.cm**2, 'delay_pump': [0]*u.ps,
                'pulse_width': [0.15]*u.ps, 'multilayer_absorption': False,
                'wavelength': 800*u.nm, 'theta': 90*u.deg}
h.heat_diffusion = True
h.boundary_conditions = {'top_type': 'isolator', 'bottom_type': 'isolator'}
t0 = time.time()
temp_map, delta_temp = h.get_temp_map(delays, 300*u.K)
print(f'heat: {time.time()-t0:.1f} s, max dT = {np.max(temp_map)-300:.0f} K')

# equilibrium canting in the field: m_z = Ms H/(2 (K_x - K_z))
mz0 = Ms*H_ext[2]/(2*(K_x - K_z))
theta0 = np.arccos(mz0)
init_mag = np.array([1.0, theta0, 0.0])
print(f'equilibrium m_z = {mz0:.3f}, theta = {np.degrees(theta0):.1f} deg')

weights = np.exp(-z[:n_mag]/d_probe)
weights /= weights.sum()

moke = ud.PolarMOKE(S, True, 400*u.nm, save_data=False, disp_messages=False)
results = {'t': t, 'z': z, 'n_mag': n_mag, 'temp_map': temp_map,
           'moke_sensitivity': moke.sensitivity()}
for alpha in ALPHAS:
    TbFe2.gilbert_damping = alpha
    for back in (False, True):
        opts = dict(force_recalc=True, save_data=False, disp_messages=False,
                    progress_bar=False)
        ph = ud.PhononNum(S, **opts)
        llg = ud.LLG(S, **opts)
        me = ud.MagnetoElastic(S, phonon=ph, magnetization=llg, back_action=back, **opts)
        me.ode_options.update({'rtol': 1e-6, 'atol': 1e-8})
        t0 = time.time()
        res = me.calc_maps(delays, temp_map, delta_temp, H_ext=H_ext, init_mag=init_mag,
                           mag_norm_map=np.ones((len(t), L)))
        mz = ud.helpers.convert_polar_to_cartesian(res['magnetization_map'])[:, :n_mag, 2]
        key = f'a{alpha}_{"two" if back else "one"}'
        results[key + '_mz'] = mz
        results[key + '_strain'] = res['strain_map'][:, :n_mag]
        results[key + '_stress'] = res['stress_map'][:, :n_mag]
        # polar MOKE of the circular modes through the strained stack
        mag_z = np.zeros((len(t), L))
        mag_z[:, :n_mag] = mz
        signals = moke.calc_signals(mag_z=mag_z, strain_map=res['strain_map'])
        results[key + '_kerr'] = signals['kerr']
        print(f'{key}: {time.time()-t0:.1f} s, probe mz range '
              f'{np.ptp(mz @ weights):.4f}')
np.savez(OUT, **results)
