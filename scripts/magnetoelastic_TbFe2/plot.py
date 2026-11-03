import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

data = np.load(sys.argv[1])
out = sys.argv[2]
t, z, n_mag = data['t'], data['z']*1e9, int(data['n_mag'])
zc = z[:n_mag]
w = np.exp(-zc/18.0)
w /= w.sum()

ONE, TWO = '#2a78d6', '#eb6834'
INK, INK2, GRID, SURF = '#0b0b0b', '#52514e', '#e4e3df', '#fcfcfb'
div = LinearSegmentedColormap.from_list('bgr', ['#104281', '#5598e7', '#f0efec', '#e66767',
                                                '#a32b2b'])
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.facecolor': SURF,
                     'figure.facecolor': 'white', 'axes.spines.top': False,
                     'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'lines.linewidth': 2, 'legend.frameon': False})


def probe(key):
    return data[key] @ w


# ------------------------------------------------------------ figure 1: traces
fig, axes = plt.subplots(3, 1, figsize=(7.5, 8.6), sharex=True,
                         gridspec_kw={'height_ratios': [1, 1.2, 1.2]})
ax = axes[0]
ax.plot(t, 1e3*probe('a0.1_one_strain'), color=ONE, label='einseitig')
ax.plot(t, 1e3*probe('a0.1_two_strain'), color=TWO, ls='--', label='beidseitig')
ax.set_ylabel(r'$\langle\eta_{zz}\rangle_{18\,\mathrm{nm}}$ ($10^{-3}$)')
ax.set_title('Dehnung im Probe-Volumen (α = 0,1)', loc='left', color=INK)
ax.legend(loc='upper right')

for ax, alpha, panel in ((axes[1], '0.1', 'b'), (axes[2], '2.0', 'c')):
    one = probe(f'a{alpha}_one_mz')
    two = probe(f'a{alpha}_two_mz')
    ax.plot(t, one - one[0], color=ONE, label='einseitig: Strain → m')
    ax.plot(t, two - two[0], color=TWO, label='beidseitig: Strain ⇄ m')
    ax.set_ylabel(r'$\Delta\langle m_z\rangle_{18\,\mathrm{nm}}$')
    ax.set_title(f'({panel}) $m_z$-Dynamik, Gilbert-Dämpfung α = {alpha.replace(".", ",")}',
                 loc='left', color=INK)
    ax.legend(loc='lower right')
axes[0].set_title('(a) Dehnung im Probe-Volumen (Gewichtung exp(−z/18 nm))', loc='left',
                  color=INK)
axes[-1].set_xlabel('Verzögerung (ps)')
axes[-1].set_xlim(t[0], t[-1])
for ax in axes:
    ax.axvline(230, color=INK2, lw=0.8, ls=':')
axes[0].text(233, 0.25, 'Echo von der\nTbFe$_2$/Nb-Grenzfläche', color=INK2, fontsize=9,
             va='bottom')
fig.suptitle('TbFe$_2$(110) 450 nm / Nb / Al$_2$O$_3$, 1 mJ/cm² absorbiert, '
             r'$\mu_0H_z$ = 1,3 T', x=0.01, ha='left', fontsize=11, color=INK)
fig.tight_layout()
fig.savefig(out + '_traces.png', dpi=200)

# ------------------------------------------------------------ figure 2: zoom on the echo
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=False)
sel = (t > 200) & (t < 290)
for ax, alpha in zip(axes, ('0.1', '2.0')):
    one = probe(f'a{alpha}_one_mz')
    two = probe(f'a{alpha}_two_mz')
    ax.plot(t[sel], one[sel] - one[0], color=ONE, label='einseitig')
    ax.plot(t[sel], two[sel] - two[0], color=TWO, label='beidseitig')
    ax.set_title(f'Echo bei ~230 ps, α = {alpha.replace(".", ",")}', loc='left', color=INK)
    ax.set_xlabel('Verzögerung (ps)')
    ax.legend(loc='best')
axes[0].set_ylabel(r'$\Delta\langle m_z\rangle_{18\,\mathrm{nm}}$')
fig.tight_layout()
fig.savefig(out + '_echo.png', dpi=200)

# ------------------------------------------------------------ figure 3: depth-time maps
alpha = '0.1'
one = data[f'a{alpha}_one_mz']
two = data[f'a{alpha}_two_mz']
d_one, d_two = one - one[:1], two - two[:1]
diff = two - one
fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), sharey=True)
lim = np.max(np.abs(np.r_[d_one.ravel(), d_two.ravel()]))
for ax, val, title in ((axes[0], d_one, r'einseitig: $\Delta m_z(z,t)$'),
                       (axes[1], d_two, r'beidseitig: $\Delta m_z(z,t)$')):
    im = ax.pcolormesh(t, zc, val.T, cmap=div, vmin=-lim, vmax=lim, shading='auto',
                       rasterized=True)
    ax.set_title(title, loc='left', color=INK)
    ax.grid(False)
fig.colorbar(im, ax=axes[:2], label=r'$\Delta m_z$', pad=0.02)
dl = np.max(np.abs(diff))
im = axes[2].pcolormesh(t, zc, diff.T, cmap=div, vmin=-dl, vmax=dl, shading='auto',
                        rasterized=True)
axes[2].set_title(r'Differenz beidseitig − einseitig', loc='left', color=INK)
axes[2].grid(False)
fig.colorbar(im, ax=axes[2], label=r'$m_z^\mathrm{two} - m_z^\mathrm{one}$', pad=0.02)
axes[0].set_ylabel('Tiefe z in TbFe$_2$ (nm)')
axes[0].invert_yaxis()
for ax in axes:
    ax.set_xlabel('Verzögerung (ps)')
fig.suptitle(f'Ortsaufgelöste $m_z$-Dynamik, α = {alpha.replace(".", ",")}', x=0.01, y=1.04,
             ha='left', color=INK)
fig.savefig(out + '_maps.png', dpi=200, bbox_inches='tight')

# summary numbers
for alpha in ('0.1', '2.0'):
    one = probe(f'a{alpha}_one_mz')
    two = probe(f'a{alpha}_two_mz')
    print(alpha, 'max |dmz| one %.4f two %.4f, max |two-one| %.4f' % (
        np.max(np.abs(one - one[0])), np.max(np.abs(two - two[0])), np.max(np.abs(two - one))))
