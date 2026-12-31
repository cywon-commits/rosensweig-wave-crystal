"""figures/fig5_bound_and_leakage.png: where the wall mode is bound, and how fast it radiates elsewhere.

(a) bulk bands along k_x on the k_y line of K (script 16): the upper Dirac band returns at k_x = 0;
(b) band ranges over k_x against q_y with the envelope wall modes omega_D^2 -+ v q_y of the two walls (scripts 18, 19);
(c) radiative width over the gap against Theta (script 18) with the viscous width 1/Q_top (scripts 11, 20).
Usage: python make_fig5.py [output.png]"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import csv
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from _common import DATA, FIG

STYLE = {'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
         'legend.fontsize': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 400,
         'savefig.bbox': 'tight', 'legend.frameon': False, 'axes.titlelocation': 'left', 'axes.titleweight': 'regular'}
RED, BLUE, GREY, DARK = '#B2182B', '#2166AC', '0.62', '0.25'


def width_at_midgap(c, key):
    """Interpolate a width of script 18 to the k_x where the continuum is on shell with the gap centre."""
    lamD = 0.5 * (c['levels_plus'][3] + c['levels_plus'][4])
    pts = sorted((p for p in c['points'] if p['kx'] <= 0.15), key=lambda p: p['kx'])  # rising branch below the band maximum
    x = [p['lam_c'] for p in pts]
    assert all(np.diff(x) > 0)
    if not (x[0] <= lamD <= x[-1]):
        return np.nan
    return float(np.exp(np.interp(lamD, x, np.log([p[key] for p in pts]))))


def formula_sharp(c, r=0.9):
    """Single-channel sharp-wall width over the gap, m r^2 |T(dk)|^2 / |d lam_c/d k_x|, at the gap centre."""
    lamD = 0.5 * (c['levels_plus'][3] + c['levels_plus'][4])
    pts = sorted((p for p in c['points'] if p['kx'] <= 0.15), key=lambda p: p['kx'])
    x = [p['lam_c'] for p in pts]
    if not (x[0] <= lamD <= x[-1]):
        return np.nan
    ks = np.interp(lamD, x, [p['kx'] for p in pts])
    dl = np.interp(lamD, x, [p['dlam_dkx'] for p in pts])
    dk, xi = c['b'] / 2 - ks, c['xi']
    return float(c['m'] * r ** 2 * 4 * dk ** 2 * xi ** 3 / (1 + dk ** 2 * xi ** 2) ** 2 / dl)


def load_widths():
    rows = []
    for f in sorted(DATA.glob('leakage_coupling_Th*.json')):
        c = json.loads(f.read_text())
        g = {w: [width_at_midgap(c, f'gamma_over_gap_{w}_{o}') for o in ('K', 'kstar')]
             for w in ('sharp_minus', 'sharp_plus', 'tanh_minus', 'tanh_plus')}
        rows.append(dict(Theta=c['Theta'], m=c['m'], v=c['v'], xi=c['xi'], formula=formula_sharp(c), **{k: v for k, v in g.items()}))
    return sorted(rows, key=lambda r: r['Theta'])


def fig5():
    plt.rcParams.update(STYLE)
    parts = [np.load(DATA / f'projected_chi0.5_N18_{t}.npz') for t in ('Th039_neg', 'Th039_pos')]
    b = float(parts[0]['b'])
    kx = parts[0]['kx']
    qy = np.concatenate([p['qy'][:int(p['done'])] for p in parts]) * b
    lam = np.concatenate([p['lam'][:int(p['done'])] for p in parts])
    lo, hi = list(lam.min(1)), list(lam.max(1))
    ext = DATA / 'projected_chi0.5_N18_Th039_ext.npz'
    if ext.exists():
        z = np.load(ext)
        n = int(z['done'])
        qy = np.concatenate([qy, z['qy'][:n] * b])
        lo += list(z['lam'][:n].min(1))
        hi += list(z['lam'][:n].max(1))
    o = np.argsort(qy)
    qy, lo, hi = qy[o], np.array(lo)[o], np.array(hi)[o]
    i0 = int(np.argmin(np.abs(np.concatenate([p['qy'][:int(p['done'])] for p in parts]))))
    c39 = json.loads((DATA / 'leakage_coupling_Th0.39.json').read_text())
    v, m = c39['v'], 0.5 * (c39['levels_plus'][4] - c39['levels_plus'][3])
    lamD = 0.5 * (c39['levels_plus'][4] + c39['levels_plus'][3])

    fig, (a, bx, c) = plt.subplots(1, 3, figsize=(7.2, 2.75), gridspec_kw=dict(wspace=0.5))
    # (a)
    for n in range(7):
        a.plot(kx, lam[i0, :, n], '-', lw=1.3 if n in (3, 4) else 0.8, color=RED if n in (3, 4) else GREY)
    ks = np.interp(lamD, lam[i0, :6, 4], kx[:6])
    a.plot([ks], [lamD], 'o', ms=4, mfc='w', mec=DARK, mew=0.8)
    a.plot([0.5], [lamD], 'o', ms=4, color=DARK)
    a.annotate('', xy=(ks + 0.008, lamD), xytext=(0.492, lamD), arrowprops=dict(arrowstyle='<->', color=DARK, lw=0.7))
    a.annotate(r'$\Delta k \approx k_c/2$', xy=(0.36, lamD - 0.002), xytext=(0.36, 0.163), ha='center', fontsize=8, color=DARK,
               arrowprops=dict(arrowstyle='-', color=DARK, lw=0.5, shrinkA=1, shrinkB=0))
    a.text(0.015, 0.395, 'Dirac bands', color=RED, fontsize=8)
    a.set(xlabel=r'$k_x/k_c$  ($K$ at 0.5)', ylabel=r'$\omega^2$  ($g k_c$)', ylim=(0.05, 0.42), xlim=(0, 0.5),
          title=r'Bands at $k_y = K_y$')
    # (b)
    for n in range(6):
        bx.fill_between(qy, lo[:, n], hi[:, n], color=RED if n in (3, 4) else GREY, alpha=0.45 if n in (3, 4) else 0.5, lw=0)
    q = np.linspace(-m / v, m / v, 400)
    edge_lo, edge_hi = np.interp(q, qy, hi[:, 3]), np.interp(q, qy, lo[:, 4])
    wm = lamD - v * q
    bound = (wm > edge_lo) & (wm < edge_hi)
    bx.plot(q, wm, '--', color=BLUE, lw=0.9)
    bx.plot(q[bound], wm[bound], '-', color=BLUE, lw=2.2)
    bx.plot(q, lamD + v * q, '--', color=DARK, lw=0.9)
    qb = q[bound]
    bx.set(xlabel=r'$q_y/k_c$', ylabel=r'$\omega^2$  ($g k_c$)', xlim=(-0.1, 0.1), ylim=(0.17, 0.30),
           title='Wall modes')
    bx.text(-0.097, 0.290, r'wall $-\!\to\!+$', color=BLUE, fontsize=8)
    bx.text(-0.097, 0.280, '(thick: bound)', color=BLUE, fontsize=7)
    bx.text(0.097, 0.290, r'wall $+\!\to\!-$', color='0.1', fontsize=8, ha='right')
    # (c)
    W = load_widths()
    Th = np.array([r['Theta'] for r in W])
    mean = lambda k: np.array([np.nanmean(r[k]) for r in W])  # noqa: E731
    sm, sp, tm = mean('sharp_minus'), mean('sharp_plus'), mean('tanh_minus')
    c.loglog(Th, sm, 'o-', color=BLUE, ms=4, lw=1.0)
    c.loglog(Th, sp, 's--', color=DARK, ms=3.5, mfc='w', lw=0.8)
    c.loglog(Th, tm, '^-', color=BLUE, ms=4, mfc='w', lw=0.8)
    fm = np.array([r['formula'] for r in W])
    c.loglog(Th, fm, ':', color=BLUE, lw=1.0)
    below = tm < 1e-8
    for x_ in Th[below]:
        c.annotate('', xy=(x_, 1.3e-8), xytext=(x_, 1.5e-7), arrowprops=dict(arrowstyle='->', color=BLUE, lw=0.7))
    rows = [r for r in csv.DictReader(open(DATA / 'nonlinear_dirac_chi0.5_N18.csv')) if float(r['Theta']) > 0.1]
    ex = json.loads((DATA / 'experiment_numbers.json').read_text())
    bf = [k for k in ex if k.startswith('Boyer')][0]
    Tq = np.array([s['Theta'] for s in ex[bf]['states']])
    Q1 = np.array([s['Qtop_at_1mPas'] for s in ex[bf]['states']])
    c.loglog(Tq, 1 / Q1, '-', color=RED, lw=1.2)
    c.set(xlabel=r'triad phase $\Theta$', ylabel='width / Dirac gap', xlim=(0.11, 0.8), ylim=(1e-8, 2),
          title='Loss of the wall mode')
    c.set_xticks([0.2, 0.4, 0.7]); c.set_xticklabels(['0.2', '0.4', '0.7']); c.minorticks_off()
    c.text(0.76, 0.5, 'viscous, 1 mPa s', color=RED, fontsize=7, ha='right')
    c.text(0.118, 0.045, 'formula', color=BLUE, fontsize=7)
    c.text(0.76, 0.006, 'radiative,', color=BLUE, fontsize=7, ha='right')
    c.text(0.76, 0.0016, 'step wall', color=BLUE, fontsize=7, ha='right')
    c.text(0.76, 2e-7, r'wall of width $\xi$', color=BLUE, fontsize=7, ha='right')
    for axx, l in zip((a, bx, c), 'abc'):
        axx.text(-0.24, 1.06, l, transform=axx.transAxes, fontweight='bold', fontsize=10)
    return fig, dict(q_bound=(float(qb.min()), float(qb.max())) if qb.size else None, lam_bound=(float(wm[bound].min()), float(wm[bound].max())) if qb.size else None,
                     widths=[dict(Theta=float(a_), sharp_minus=float(b_), sharp_plus=float(c_), tanh_minus=float(d_), formula_r09=float(e_)) for a_, b_, c_, d_, e_ in zip(Th, sm, sp, tm, fm)])


if __name__ == '__main__':
    fig, info = fig5()
    out = sys.argv[1] if len(sys.argv) > 1 else FIG / 'fig5_bound_and_leakage.png'
    fig.savefig(out)
    fig.savefig(pathlib.Path(out).with_suffix('.pdf'))  # vector copy for the manuscript
    print('saved', out, json.dumps(info))
