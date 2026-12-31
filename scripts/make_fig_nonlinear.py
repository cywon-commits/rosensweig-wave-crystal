"""Figure for the nonlinear Theta != 0 equilibria: figures/fig_nonlinear_dirac.png.
Reads data/nonlinear_dirac_chi*_N18.csv and nonlinear_dirac_summary.json (script 11), nonlinear_theta_chi*_N24.npz
(script 09) and nonlinear_chern_chi0.5_N18_H0.00711.npz (script 10)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import csv
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from _common import DATA, FIG
from wavecrystal import model as M, chern as CH
from wavecrystal.amplitude import theta_reduced

plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
                     'axes.titlelocation': 'left', 'xtick.direction': 'out', 'ytick.direction': 'out'})
COL = {0.5: '#1f6fb4', 1.0: '#d35f00'}
LAB = {0.5: r'$\chi=0.5$', 1.0: r'$\chi=1$'}
summ = json.loads((DATA / 'nonlinear_dirac_summary.json').read_text())


def table(chi, N=18):
    with open(DATA / f'nonlinear_dirac_chi{chi:g}_N{N}.csv') as f:
        rd = csv.reader(f)
        head = next(rd)
        rows = np.array([[float(x) if x not in ('', 'nan') else np.nan for x in r] for r in rd])
    return {h: rows[:, i] for i, h in enumerate(head)}


fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.0))
fig.subplots_adjust(wspace=0.5, hspace=0.75)
a, b, c, d, e, f = ax.ravel()
for chi in (0.5, 1.0):
    s = summ[f'{chi:g}_N18']
    t = table(chi)
    P = M.params(0.0, 1 + chi)
    gam = 3 * chi / (2 + chi)
    Th, H = t['Theta'], t['H']
    # (a) Theta(H)
    a.loglog(H, Th, 'o', ms=3, color=COL[chi], label=LAB[chi] + ' nonlinear')
    Hs = np.geomspace(H.min(), H.max(), 100)
    a.loglog(Hs, [theta_reduced(h, gam, s['R0'], np.pi / 2) for h in Hs], '--', lw=0.9, color=COL[chi])
    a.loglog(H, t['Theta_reduced_measR'], '-', lw=0.9, color=COL[chi], alpha=0.6)
    # (b), (c) doublet splittings per Theta
    sel = Th < 0.75
    b.plot(Th[sel], t['split_upper_per_Theta'][sel], 'o', ms=3, color=COL[chi])
    c.plot(Th[sel], t['split_lower_per_Theta'][sel], 'o', ms=3, color=COL[chi])
    R = s['R0'] * t['R_over_R0']
    b.plot(Th[sel], (2 * np.sqrt(3) * M.t_an(P) * R * np.sin(Th / 3) / Th)[sel], '--', lw=0.9, color=COL[chi])
    for axx, key in ((b, 'upper'), (c, 'lower')):
        axx.plot([0, 0.12], [s[f'formula_{key}']] * 2, ':', lw=1.2, color=COL[chi])
        axx.plot([0, 0.12], [s[f'formula_{key}_ffit']] * 2, '-', lw=1.2, color=COL[chi])
    z24 = DATA / f'nonlinear_theta_chi{chi:g}_N24.npz'
    if z24.exists():
        r24 = np.load(z24)['rows']
        L = r24[:, 7:13]
        if r24.shape[1] >= 19:
            lab = r24[:, 13:19].astype(int)
            up = np.array([abs(L[i, 3 + list(lab[i, 3:6]).index(1)] - L[i, 3 + list(lab[i, 3:6]).index(-1)])
                           if sorted(lab[i, 3:6]) == [-1, 0, 1] else np.nan for i in range(len(L))])
            lo = np.array([abs(L[i, list(lab[i, 0:3]).index(1)] - L[i, list(lab[i, 0:3]).index(-1)])
                           if sorted(lab[i, 0:3]) == [-1, 0, 1] else np.nan for i in range(len(L))])
        else:
            up, lo = L[:, 4] - L[:, 3], L[:, 1] - L[:, 0]
        k = (r24[:, 1] > 1e-6) & ((r24[:, 1] < 0.05) | (r24.shape[1] >= 19))
        b.plot(r24[k, 1], up[k] / r24[k, 1], 's', ms=4.5, mfc='none', mew=0.8, color=COL[chi])
        c.plot(r24[k, 1], lo[k] / r24[k, 1], 's', ms=4.5, mfc='none', mew=0.8, color=COL[chi])
    # (e) xi, (f) Q_top at eta = 5 mPa s
    e.semilogy(Th[sel], t['xi'][sel], 'o', ms=3, color=COL[chi])
    e.semilogy(Th[sel], t['xi_OR'][sel], '--', lw=0.9, color=COL[chi])
    f.plot(Th[sel], t['Qtop_eta5'][sel], 'o', ms=3, color=COL[chi])
    f.plot(Th[sel], t['QOR_eta5'][sel], '--', lw=0.9, color=COL[chi])

a.set_xlabel('template strength $H$'); a.set_ylabel(r'triple phase $\Theta$')
a.set_title(r'$\Theta(H)$ vs reduced relation', fontsize=8)
a.plot([], [], 'k--', lw=0.9, label=r'(II-4), $R=R_0$'); a.plot([], [], 'k-', lw=0.9, alpha=0.6, label='(II-4), measured $R$')
a.legend(loc='lower right', handlelength=1.6, fontsize=6)
for axx, ttl in ((b, 'upper doublet (wall gap)'), (c, 'lower doublet')):
    axx.set_xlabel(r'$\Theta$'); axx.set_ylabel(r'splitting $\Delta\omega^2/\Theta$'); axx.set_title(ttl, fontsize=8)
    axx.set_ylim(bottom=0)
b.plot([], [], 'ko', ms=3, label='nonlinear $N=18$'); b.plot([], [], 'ks', ms=4.5, mfc='none', mew=0.8, label='nonlinear $N=24$')
b.plot([], [], 'k--', lw=0.9, label='single triplet $O(R)$'); b.plot([], [], 'k:', lw=1.2, label='6.4 formula, $f=2$')
b.plot([], [], 'k-', lw=1.2, label='6.4 formula, fitted $f$')
b.legend(loc='upper center', bbox_to_anchor=(0.6, -0.28), ncol=3, fontsize=6, handlelength=1.6, columnspacing=0.8)
c.set_ylim(0, 0.06)

# (d) cumulative Berry flux of the upper doublet, chi = 0.5
zc = np.load(DATA / 'nonlinear_chern_chi0.5_N18_H0.00711.npz')
rs = zc['radii']
d.plot(rs, zc['C_b3'], 'o', ms=3.5, color=COL[0.5], label=r'lower member ($\omega^2_-$)')
d.plot(rs, zc['C_b4'], 'v', ms=3.5, color=COL[0.5], label=r'upper member ($\omega^2_+$)')
s5 = summ['0.5_N18']
lam = zc['lamK']
D2 = (lam[4] - lam[3]) / 2
v2 = s5['v2_upper']
rr = np.linspace(0, rs.max(), 200)
dir_ = 0.5 * (1 - D2 / np.sqrt(D2 ** 2 + v2 ** 2 * rr ** 2))
d.plot(rr, dir_, '-', lw=0.9, color='0.35', label='massive Dirac, nonlinear $m, v$')
d.plot(rr, -dir_, '-', lw=0.9, color='0.35')
P5 = M.params(0.0, 1.5)
r3, C3 = CH.chern_disk(float(zc['R'].mean()), float(zc['Theta']), P5, '3', rmax=rs.max(), nr=40, nphi=72)
d.plot(r3, C3[:, 1], ':', lw=1.1, color='0.35', label='single triplet $O(R)$')
d.plot(r3, C3[:, 2], ':', lw=1.1, color='0.35')
d.axhline(0, color='0.8', lw=0.6)
d.set_xlabel(r'disk radius $|q-K|\,/k_c$'); d.set_ylabel('Berry flux / $2\\pi$')
d.set_title(r'Berry flux, $\chi=0.5$, $\Theta=%.2f$' % float(zc['Theta']), fontsize=8)
d.legend(loc='upper center', bbox_to_anchor=(0.5, -0.3), ncol=2, fontsize=6, handlelength=1.6, columnspacing=0.8)
d.set_ylim(-0.52, 0.52)

e.set_xlabel(r'$\Theta$'); e.set_ylabel(r'$\xi = v/m$ ($1/k_c$)')
e.set_title('wall-mode width', fontsize=8)
f.set_xlabel(r'$\Theta$'); f.set_ylabel(r'$Q_{\rm top}$ ($\eta = 5$ mPa s)')
f.set_title(r'decay length / $\xi$', fontsize=8)
for chi in (0.5, 1.0):
    f.plot([], [], 'o', ms=3, color=COL[chi], label=LAB[chi])
f.plot([], [], 'k--', lw=0.9, label='$O(R)$, same $R$')
f.legend(loc='upper left', fontsize=6)
for axx, l in zip(ax.ravel(), 'abcdef'):
    axx.text(-0.34, 1.08, l, transform=axx.transAxes, fontweight='bold', fontsize=9)
out = FIG / 'fig_nonlinear_dirac.png'
fig.savefig(out)
print('saved', out)
