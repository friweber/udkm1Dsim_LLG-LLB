"""Polar MOKE (Kerr rotation and ellipticity of the circular modes) of the
one-way and two-way coupled TbFe2 simulations, compared to the data extracted
from Walz et al., APL 127, 052406 (2025).

    python plot_moke.py tbfe2_results.npz walz_data.txt out_prefix
"""
import sys

import matplotlib.pyplot as plt
import numpy as np

res = np.load(sys.argv[1])
data_file = sys.argv[2]
out = sys.argv[3]

t, z, n_mag = res['t'], res['z']*1e9, int(res['n_mag'])
zc = z[:n_mag]
ALPHAS = sorted({k.split('_')[0][1:] for k in res.files if k.startswith('a')}, key=float)

ONE, TWO, DATA, REF = '#2a78d6', '#eb6834', '#0b0b0b', '#1baf7a'
INK, INK2, GRID, SURF = '#0b0b0b', '#52514e', '#e4e3df', '#fcfcfb'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.facecolor': SURF,
                     'figure.facecolor': 'white', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'lines.linewidth': 2, 'legend.frameon': False})


def read_tables(path):
    """table 1 (echo of the uncapped sample) and table 3 (quasi-static strain)"""
    rows1, rows3, table = [], [], 0
    for line in open(path):
        line = line.strip()
        if line.startswith('delay_ps'):
            table = 1
            continue
        if 'TABLE 2' in line:
            table = 2
        if 'TABLE 3' in line:
            table = 3
        if not line or line.startswith('#'):
            continue
        parts = line.split()
        try:
            values = [float(p) for p in parts]
        except ValueError:
            continue
        if table == 1:
            rows1.append(values)
        elif table == 3:
            rows3.append(values)
    return np.array(rows1), np.array(rows3)


echo, quasi = read_tables(data_file)

# sign of the Kerr rotation and ellipticity for m_z > 0, so that all MOKE
# signals are shown with the sign of the change of m_z
SIGN = np.sum(res['moke_sensitivity'])
SIGN_ROT, SIGN_ELL = np.sign(SIGN.real), np.sign(SIGN.imag)

w = np.exp(-zc/18.0)
w /= w.sum()


def weighted_strain(alpha, kind):
    return res[f'a{alpha}_{kind}_strain'] @ w


def kerr(alpha, kind):
    k = res[f'a{alpha}_{kind}_kerr']
    return k - k[np.argmin(np.abs(t + 5))]


def echo_signal(tt, y, window=(180, 280), quiet=((180, 202), (266, 280))):
    """background subtraction by a quadratic fit outside of the echo and
    normalization to the largest absolute value, keeping the sign"""
    sel = (tt >= window[0]) & (tt <= window[1])
    bg = np.zeros_like(tt, dtype=bool)
    for a, b in quiet:
        bg |= (tt >= a) & (tt <= b)
    p = np.polyfit(tt[bg], y[bg], 2)
    s = y[sel] - np.polyval(p, tt[sel])
    return tt[sel], s/np.max(np.abs(s))


def peak_time(tt, y):
    i = np.argmax(y)
    # parabolic refinement
    if 0 < i < len(y) - 1:
        a, b, c = y[i-1], y[i], y[i+1]
        return tt[i] + 0.5*(a - c)/(a - 2*b + c)*(tt[1] - tt[0])
    return tt[i]


# ------------------------------------------------------------ figure 1: overview
fig, axes = plt.subplots(3, 2, figsize=(11, 9), sharex=True)
gs = axes[0, 0].get_gridspec()
for ax in axes[0, :]:
    ax.remove()
ax = fig.add_subplot(gs[0, :])
ax.plot(t, 100*weighted_strain(ALPHAS[0], 'one'), color=ONE, label='einseitig')
ax.plot(t, 100*weighted_strain(ALPHAS[0], 'two'), color=TWO, ls='--', label='beidseitig')
ax.plot(quasi[:, 0], quasi[:, 1], 'o', color=DATA, ms=6, mfc='none', mew=1.5,
        label='Walz et al. (quasistatisch, unbedeckt)')
ax.set_xlim(-10, 400)
ax.set_ylabel(r'$\langle\eta_{zz}\rangle_{18\,\mathrm{nm}}$ (%)')
ax.set_title(f'(a) Dehnung im Probe-Volumen (α = {ALPHAS[0]})', loc='left', color=INK)
ax.legend(loc='upper right')
ax.axvline(230, color=INK2, lw=0.8, ls=':')

for row, alpha in zip((1, 2), (ALPHAS[0], ALPHAS[-1])):
    for col, (part, name) in enumerate(((np.real, r'$\Delta\theta_K$'),
                                        (np.imag, r'$\Delta\epsilon_K$'))):
        ax = axes[row, col]
        ax.plot(t, 1e3*part(kerr(alpha, 'one')), color=ONE, label='einseitig: Strain → m')
        ax.plot(t, 1e3*part(kerr(alpha, 'two')), color=TWO, label='beidseitig: Strain ⇄ m')
        ax.axvline(230, color=INK2, lw=0.8, ls=':')
        ax.set_ylabel(name + ' (mrad)')
        label = 'Kerr-Rotation' if col == 0 else 'Kerr-Elliptizität'
        ax.set_title(f'({"bcde"[2*(row-1)+col]}) {label}, α = {alpha.replace(".", ",")}',
                     loc='left', color=INK)
        if row == 2:
            ax.set_xlabel('Verzögerung (ps)')
axes[1, 1].legend(loc='lower right')
fig.suptitle('TbFe$_2$(110) 450 nm / Nb / Al$_2$O$_3$, polarer MOKE bei 400 nm '
             '(zirkulare Moden, Transfermatrix)', x=0.01, ha='left', color=INK)
fig.tight_layout()
fig.savefig(out + '_moke_overview.png', dpi=200)

# ------------------------------------------------------------ figure 2: echo vs. data
fig, axes = plt.subplots(1, len(ALPHAS) + 1, figsize=(4.0*(len(ALPHAS) + 1), 3.9),
                         sharey=True)
ax = axes[0]
ax.plot(echo[:, 0], echo[:, 1], 'o', color=DATA, ms=5, mfc='none', mew=1.3,
        label='Exp. Reflektivität')
ax.plot(echo[:, 0], echo[:, 3], color=REF, lw=1.5, ls='-.', label='Walz et al. Simulation')
tt, s = echo_signal(t, weighted_strain(ALPHAS[0], 'one'))
ax.plot(tt, s, color=ONE, label='diese Arbeit, einseitig')
tt, s = echo_signal(t, weighted_strain(ALPHAS[0], 'two'))
ax.plot(tt, s, color=TWO, ls='--', label='diese Arbeit, beidseitig')
ax.set_title('(a) Dehnung am Echo', loc='left', color=INK)
ax.set_ylabel('normiert, Untergrund abgezogen\n(MOKE mit Vorzeichen von $\\Delta m_z$)')
ax.legend(loc='lower left', fontsize=8)

summary = [('Exp. Reflektivität', peak_time(echo[:, 0], echo[:, 1])),
           ('Exp. trMOKE', peak_time(echo[:, 0], echo[:, 2]))]
for ax, alpha, letter in zip(axes[1:], ALPHAS, 'bcdef'):
    ax.plot(echo[:, 0], echo[:, 2], 'o', color=DATA, ms=5, mfc='none', mew=1.3,
            label='Exp. trMOKE')
    if alpha == '2.0':
        ax.plot(echo[:, 0], echo[:, 4], color=REF, lw=1.5, ls='-.',
                label='Walz et al. LLG, α = 2')
    for kind, color, label in (('one', ONE, 'einseitig'), ('two', TWO, 'beidseitig')):
        tt, s = echo_signal(t, SIGN_ROT*np.real(kerr(alpha, kind)))
        ax.plot(tt, s, color=color, label=f'{label}, $\\theta_K$')
        summary.append((f'α={alpha} {label} θ_K', peak_time(tt, s)))
        tt, s = echo_signal(t, SIGN_ELL*np.imag(kerr(alpha, kind)))
        ax.plot(tt, s, color=color, lw=1.2, ls=':', label=f'{label}, $\\epsilon_K$')
        summary.append((f'α={alpha} {label} ε_K', peak_time(tt, s)))
    ax.set_title(f'({letter}) MOKE am Echo, α = {alpha.replace(".", ",")}', loc='left',
                 color=INK)
    ax.legend(loc='lower left', fontsize=7)
for ax in axes:
    ax.set_xlabel('Verzögerung (ps)')
    ax.set_xlim(195, 275)
    ax.axvline(230, color=INK2, lw=0.8, ls=':')
fig.tight_layout()
fig.savefig(out + '_moke_echo.png', dpi=200)

# ------------------------------------------------------------ figure 3: depth sensitivity
sens = res['moke_sensitivity'][:n_mag]
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(zc, 1e3*sens.real/2, color=ONE, label=r'$\partial\theta_K/\partial m_z$ pro nm')
ax.plot(zc, 1e3*sens.imag/2, color=TWO, label=r'$\partial\epsilon_K/\partial m_z$ pro nm')
ax.plot(zc, 1e3*np.abs(sens[0])/2*np.exp(-zc/18), color=INK2, lw=1, ls='--',
        label='exp(−z/18 nm), skaliert')
ax.set_xlim(0, 60)
ax.set_xlabel('Tiefe z (nm)')
ax.set_ylabel('Empfindlichkeit (mrad/nm)')
ax.set_title('MOKE-Tiefenempfindlichkeit bei 400 nm (n = 2,75, k = 2,90)', loc='left',
             color=INK)
ax.legend(loc='upper right', fontsize=8)
fig.tight_layout()
fig.savefig(out + '_moke_sensitivity.png', dpi=200)

for name, value in summary:
    print(f'{name:28s} peak at {value:7.2f} ps')
