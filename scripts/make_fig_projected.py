"""figures/fig_projected_gap.png: k_y-projected bulk bands of nonlinear equilibria (script 16) and the projected gaps.
Also writes data/projected_gap_summary.csv (band edges over k_x and the gaps between consecutive bands)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from _common import DATA, FIG, write_csv

plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 8.5, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
                     'legend.frameon': False, 'axes.titlelocation': 'left'})
C1, CG = '#B2182B', '#2166AC'
parts = [np.load(DATA / f'projected_chi0.5_N18_{t}.npz') for t in ('Th039_neg', 'Th039_pos')]
qy = np.concatenate([p['qy'][:int(p['done'])] for p in parts])
lam = np.concatenate([p['lam'][:int(p['done'])] for p in parts])
o = np.argsort(qy); qy, lam = qy[o], lam[o]
kx = parts[0]['kx']; Th = float(parts[0]['Theta'])
lo, hi = lam.min(1), lam.max(1)                       # band edges over k_x: [qy, band]
rows = []
for i, q in enumerate(qy):
    rows.append((Th, q, *lo[i, :6], *hi[i, :6], *(lo[i, 1:6] - hi[i, :5])))
extra = {}
for t in ('Th024', 'Th0'):
    f = DATA / f'projected_chi0.5_N18_{t}.npz'
    if f.exists():
        z = np.load(f); extra[t] = z
        l, h = z['lam'][0].min(0), z['lam'][0].max(0)
        rows.append((float(z['Theta']), 0.0, *l[:6], *h[:6], *(l[1:6] - h[:5])))
write_csv(DATA / 'projected_gap_summary.csv', ['Theta', 'qy'] + [f'min{n}' for n in range(6)] + [f'max{n}' for n in range(6)]
          + [f'gap{n}{n + 1}' for n in range(5)], rows)
for r in rows:
    print(f'Theta={r[0]:.3f} qy={r[1]:+.2f}  gaps 01..45:', ' '.join(f'{g:+.4f}' for g in r[14:]))

fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.42))
i0 = int(np.argmin(np.abs(qy)))
a, b, c = ax
for n in range(7):
    a.plot(kx, lam[i0, :, n], 'o-', ms=2, lw=0.8, color=C1 if n in (3, 4) else '0.35')
for n, col in ((0, CG), (3, C1)):
    if lo[i0, n + 1] > hi[i0, n]:
        a.axhspan(hi[i0, n], lo[i0, n + 1], color=col, alpha=0.15, lw=0)
a.set(xlabel=r'$k_x$  ($k_c$), $K$ at 0.5', ylabel=r'$\omega^2$  ($g k_c$)', ylim=(0.04, 0.42), xlim=(0, 0.5),
      title=r'$k_y = K_y$, $\Theta=%.2f$' % Th)
for n in range(6):
    b.fill_between(qy, lo[:, n], hi[:, n], color=C1 if n in (3, 4) else '0.55', alpha=0.55, lw=0)
b.set(xlabel=r'$q_y = k_y - K_y$  ($k_c$)', ylabel=r'projected bands $\omega^2$', ylim=(0.04, 0.42), title='Band ranges over $k_x$')
g34, g01 = lo[:, 4] - hi[:, 3], lo[:, 1] - hi[:, 0]
c.plot(qy, g34, 'o-', ms=3, color=C1, label='upper Dirac gap (bands 4|5)')
c.plot(qy, g01, 's-', ms=3, color=CG, label='lower Dirac gap (bands 1|2)')
c.axhline(0, color='0.4', lw=0.6)
c.set(xlabel=r'$q_y$  ($k_c$)', ylabel=r'projected gap in $\omega^2$', title='Projected gaps')
c.legend(loc='upper center', bbox_to_anchor=(0.5, -0.25))
for axx, l in zip(ax, 'abc'):
    axx.text(-0.2, 1.05, l, transform=axx.transAxes, fontweight='bold', fontsize=10)
fig.savefig(FIG / 'fig_projected_gap.png'); print('saved')
