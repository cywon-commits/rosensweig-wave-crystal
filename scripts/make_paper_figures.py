"""Paper II figures (stage 5 of the plan), full page width 7.2 in, from data/.
fig1_patterns_bz.png   real-space pattern at Theta = 0, pi/2, pi; Brillouin zone and the K-triplet
fig2_bands.png         Gamma-M-K-Gamma bands, Theta = 0 vs Theta != 0: O(R) model and nonlinear equilibria
fig3_gap_theta.png     K-point gaps vs Theta against 2 sqrt3 t sin(Theta/3); nonlinear enhancement
fig4_wall_modes.png    template layout, wall-mode dispersion, decay, height map
Needs: 03 (wall_supercell.npz), 11 (nonlinear_dirac_*.csv), 14 (bands_path_*.npz), 15 (gap_vs_theta.csv).
Usage: python make_paper_figures.py [1 2 3 4]"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Polygon, FancyArrowPatch
from _common import DATA, FIG
from wavecrystal import model as M
from wavecrystal import supercell as SC

plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 8.5, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
                     'legend.frameon': False, 'axes.titlelocation': 'left', 'pdf.fonttype': 42,
                     'xtick.direction': 'out', 'ytick.direction': 'out'})
CA, CB = '#B2182B', '#2166AC'          # wall A / wall B, and Theta != 0 highlight
C0, C1 = '#4D4D4D', '#B2182B'          # Theta = 0, Theta != 0
CHI_C = {0.5: '#1f6fb4', 1.0: '#d35f00'}
s3 = M.s3


def csv(name):
    return np.genfromtxt(DATA / name, delimiter=',', names=True, dtype=None, encoding=None)


def letter(ax, l, dx=-0.18, dy=1.04):
    ax.text(dx, dy, l, transform=ax.transAxes, fontweight='bold', fontsize=10, va='bottom')


def zeta0(X, Y, Theta):
    return sum(2 * np.cos(g[0] * X + g[1] * Y + Theta / 3) for g in M.G)


# ---------------------------------------------------------------- Fig. 1
def fig1():
    fig = plt.figure(figsize=(7.2, 2.25))
    gs = GridSpec(1, 6, figure=fig, width_ratios=[1, 1, 1, 0.05, 0.42, 1.3], wspace=0.1)
    a = 4 * np.pi / s3
    x = np.linspace(-1.25 * a, 1.25 * a, 301)
    X, Y = np.meshgrid(x, x, indexing='ij')
    a1, a2 = a * np.array([s3 / 2, 0.5]), a * np.array([s3 / 2, -0.5])    # a_i . G_j in 2 pi Z
    names = [r'$\Theta=0$: spikes', r'$\Theta=\pi/2$: triangles', r'$\Theta=\pi$: pits']
    for i, Th in enumerate([0.0, np.pi / 2, np.pi]):
        ax = fig.add_subplot(gs[0, i])
        im = ax.pcolormesh(x, x, zeta0(X, Y, Th).T, cmap='RdBu_r', vmin=-6, vmax=6, shading='auto', rasterized=True)
        o = -(a1 + a2) / 2
        ax.add_patch(Polygon([o, o + a1, o + a1 + a2, o + a2], closed=True, fill=False, ec='k', lw=0.7))
        ax.set_aspect('equal')
        ax.set(xticks=[], yticks=[])
        ax.set_title(names[i], fontsize=8, loc='right')
        for sp in ax.spines.values():
            sp.set_visible(False)
        letter(ax, 'abc'[i], dx=0.0, dy=1.16)
        if i == 0:
            ax.plot([x[0] + 1, x[0] + 1 + 2 * np.pi], [x[0] + 1.2] * 2, 'k-', lw=1.5)
            ax.text(x[0] + 1 + np.pi, x[0] + 2.0, r'$2\pi/k_c$', ha='center', va='bottom', fontsize=7)
    cax = fig.add_subplot(gs[0, 3])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r'$\zeta_0/R$', fontsize=8, labelpad=1)
    cb.set_ticks([-6, -3, 0, 3, 6])
    cb.ax.tick_params(labelsize=7)
    # Brillouin zone
    ax = fig.add_subplot(gs[0, 5])
    ang = np.deg2rad(30 + 60 * np.arange(6))
    Kall = M.kap * np.stack([np.cos(ang), np.sin(ang)], 1)
    ax.add_patch(Polygon(Kall, closed=True, fill=False, ec='0.35', lw=0.9))
    for j, g in enumerate(M.G):
        for sg in (1, -1):
            ax.plot(*(sg * g), 'o', ms=3.5, color='0.25' if sg == 1 else 'white', mec='0.25', mew=0.7)
        ax.annotate(rf'$\mathbf{{G}}_{j + 1}$', g, xytext=g * 1.17, ha='center', va='center', fontsize=7)
    ax.plot(0, 0, 'o', ms=3, color='0.25')
    ax.text(-0.1, 0.03, r'$\Gamma$', fontsize=7, ha='center')
    trip = M.Ktrip
    for kk in trip:
        ax.add_patch(FancyArrowPatch((0, 0), kk, arrowstyle='-|>', mutation_scale=7, lw=1.1, color=C1, shrinkA=0, shrinkB=0))
    ax.add_patch(Polygon(trip, closed=True, fill=True, fc=C1, alpha=0.10, ec=C1, lw=0.6, ls='--'))
    for kk in Kall:
        if np.min(np.linalg.norm(trip - kk, axis=1)) > 1e-6:
            ax.plot(*kk, 's', ms=3.5, mfc='white', mec='0.35', mew=0.7)
    ax.text(trip[0][0] + 0.04, trip[0][1] + 0.05, r'$K$', fontsize=8, color=C1)
    ax.text(Kall[1][0] - 0.06, Kall[1][1] + 0.07, r"$K'$", fontsize=8, color='0.35', ha='right')
    ax.text(0.5 + 0.03, -0.09, r'$M$', fontsize=7)
    ax.plot(0.5, 0, 'o', ms=2.5, color='0.25')
    pth = np.array([[0, 0], [0.5, 0], M.Kpt, [0, 0]])
    ax.plot(pth[:, 0], pth[:, 1], '-', color='0.6', lw=0.6, zorder=0)
    ax.text(-0.75, -0.62, r'flux $\Theta$', color=C1, fontsize=7, ha='center')
    ax.annotate('', xy=(-0.2, -0.1), xytext=(-0.62, -0.5), arrowprops=dict(arrowstyle='-', lw=0.4, color=C1))
    ax.set_aspect('equal')
    ax.set(xlim=(-1.3, 1.3), ylim=(-1.2, 1.2), xticks=[], yticks=[], title='')
    ax.set_title('Brillouin zone, $K$ triplet', fontsize=8, loc='right')
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.text(1.27, -1.17, r'$|\mathbf{G}_j| = k_c$', fontsize=7, ha='right')
    letter(ax, 'd', dx=0.0, dy=1.02)
    return fig


# ---------------------------------------------------------------- Fig. 2
def _bands(ax, s, ticks, lam, color, nb, lw=0.8, **kw):
    for n in range(nb):
        ax.plot(s, lam[:, n], '-', color=color, lw=lw, **kw)
    for t in ticks[1:-1]:
        ax.axvline(t, color='0.85', lw=0.5, zorder=0)
    ax.set_xticks(ticks)
    ax.set_xticklabels([r'$\Gamma$', r'$M$', r'$K$', r'$\Gamma$'], fontsize=8)
    ax.set_xlim(ticks[0], ticks[-1])


def fig2():
    o = np.load(DATA / 'bands_path_orm.npz')
    nlf = DATA / 'bands_path_nl_chi0.5_N18.npz'
    nl = np.load(nlf) if nlf.exists() else None
    have_nl = nl is not None and 'lam_H' in nl
    fig = plt.figure(figsize=(7.2, 4.9 if have_nl else 2.5))
    gs = GridSpec(2 if have_nl else 1, 3, figure=fig, width_ratios=[1, 1, 0.72], wspace=0.34, hspace=0.62)
    P = M.params(0.0, 2.0)
    ax0, ax1, axz = [fig.add_subplot(gs[0, i]) for i in range(3)]
    _bands(ax0, o['s'], o['ticks'], o['lam_0'], C0, 9)
    _bands(ax1, o['s'], o['ticks'], o['lam_pi2'], C1, 9)
    for ax in (ax0, ax1):
        ax.set_ylim(0, 0.42)
    ax0.set(ylabel=r'$\omega^2$  ($g k_c$)', title=r'$O(R)$ model, $k_cR=0.01$: $\Theta = 0$')
    ax1.set(title=r'$\Theta = \pi/2$')
    ax1.set_yticklabels([])
    w0 = M.w0sq(M.kap, P)
    for ax in (ax0, ax1):
        ax.plot(o['ticks'][2], w0, 's', ms=9, mfc='none', mec='0.3', mew=0.6)
    dq = o['zoom_dq']
    near = lambda lam: lam[:, np.argsort(np.abs(lam[len(dq) // 2] - w0))[:3]]
    z0, z1 = np.sort(near(o['zoom_0']), 1), np.sort(near(o['zoom_pi2']), 1)
    for n in range(3):
        axz.plot(dq, z0[:, n], '-', color=C0, lw=0.8, label=r'$\Theta=0$' if n == 0 else None)
        axz.plot(dq, z1[:, n], '-', color=C1, lw=1.1, label=r'$\Theta=\pi/2$' if n == 0 else None)
    up, lo = M.gaps_analytic(float(o['R']), np.pi / 2, P)
    mid = z1[len(dq) // 2]
    axz.annotate('', xy=(0.0, mid[2]), xytext=(0.0, mid[1]), arrowprops=dict(arrowstyle='<->', lw=0.6, color='k', shrinkA=0, shrinkB=0))
    axz.text(0.004, 0.5 * (mid[1] + mid[2]), r'$2\sqrt{3}\,t\sin\frac{\Theta}{3}$', fontsize=7, va='center')
    axz.set(xlim=(-0.03, 0.03), ylim=(w0 - 0.006, w0 + 0.008), xlabel=r'$q_y - K_y$  ($k_c$)',
            title=r'box: grey $0$, red $\pi/2$')
    axz.ticklabel_format(axis='y', useOffset=False)
    letter(ax0, 'a'); letter(ax1, 'b', dx=-0.08); letter(axz, 'c', dx=-0.3)
    if have_nl:
        bx0, bx1, bxz = [fig.add_subplot(gs[1, i]) for i in range(3)]
        _bands(bx0, nl['s'], nl['ticks'], nl['lam_0'], C0, 8, marker='o', ms=1.6)
        _bands(bx1, nl['s'], nl['ticks'], nl['lam_H'], C1, 8, marker='o', ms=1.6)
        ymax = 0.62
        for ax in (bx0, bx1):
            ax.set_ylim(-0.01, ymax)
        kR0 = float(nl['R_0']) * float(nl['kstar'])
        bx0.set(ylabel=r'$\omega^2$  ($g k_c$)', title=r'Nonlinear, $\chi=%.1f$: $\Theta=0$' % float(nl['chi']))
        bx1.set(title=r'$\Theta=%.2f$ (template)' % float(nl['Theta_H']))
        bx1.set_yticklabels([])
        iK = int(np.argmin(np.abs(nl['s'] - nl['ticks'][2])))
        sel = slice(max(iK - 4, 0), iK + 5)
        ds = nl['s'][sel] - nl['ticks'][2]
        for n in range(6):
            bxz.plot(ds, nl['lam_0'][sel, n], 'o-', color=C0, lw=0.8, ms=2, label=r'$\Theta=0$' if n == 0 else None)
            bxz.plot(ds, nl['lam_H'][sel, n], 'o-', color=C1, lw=1.0, ms=2, label=r'$\Theta=%.2f$' % float(nl['Theta_H']) if n == 0 else None)
        bxz.set(xlabel=r'$M\leftarrow$ path from $K$ ($k_c$) $\rightarrow\Gamma$', title=r'near $K$: grey $0$, red $%.2f$' % float(nl['Theta_H']))
        bxz.set_ylim(0.03, 0.36)
        letter(bx0, 'd'); letter(bx1, 'e', dx=-0.08); letter(bxz, 'f', dx=-0.3)
    return fig


# ---------------------------------------------------------------- Fig. 3
def fig3():
    g = csv('gap_vs_theta.csv')
    summ = json.loads((DATA / 'nonlinear_dirac_summary.json').read_text())
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 2.7))
    fig.subplots_adjust(wspace=0.32)
    Th = np.linspace(0, np.pi, 200)
    ax.plot(Th / np.pi, np.sin(Th / 3), '-', color=C1, lw=1.2)
    ax.plot(Th / np.pi, np.sin((np.pi - Th) / 3), '--', color=CB, lw=1.2)
    for R, mk, ms in ((0.0005, 'o', 3.2), (0.002, 's', 3.0), (0.01, '^', 3.2)):
        s = g[np.isclose(g['kcR'], R)][::2]
        ax.plot(s['Theta'] / np.pi, s['gap_upper_norm'], mk, ms=ms, mfc='white' if R > 0.001 else C1, mec=C1, mew=0.7)
        ax.plot(s['Theta'] / np.pi, s['gap_lower_norm'], mk, ms=ms, mfc='white' if R > 0.001 else CB, mec=CB, mew=0.7)
        ax.plot([], [], mk, ms=ms, mfc='white' if R > 0.001 else 'k', mec='k', mew=0.7, label=r'$k_cR=%g$' % R)
    # Eq. (gaps2): first order in the second-order bond t2 (data/second_order_bond.json, mu_r = 2)
    so = json.loads((DATA / 'second_order_bond.json').read_text())['by_mu']['2']
    for R in (0.002, 0.01):
        r2 = so['t2_levels'] * R / so['t_levels']
        ax.plot(Th / np.pi, np.sin(Th / 3) - r2 * np.sin(2 * Th / 3), ':', color=C1, lw=0.9)
        ax.plot(Th / np.pi, np.sin((np.pi - Th) / 3) + r2 * np.sin(2 * (np.pi - Th) / 3), ':', color=CB, lw=0.9)
    ax.plot([], [], ':', color='k', lw=0.9, label='Eq. (12)')
    ax.text(0.62, 0.40, r'upper gap: $\sin(\Theta/3)$', color=C1, fontsize=7, rotation=27)
    ax.text(0.10, 0.84, r'lower gap: $\sin[(\pi-\Theta)/3]$', color=CB, fontsize=7, rotation=-24)
    ax.set(xlabel=r'$\Theta/\pi$', ylabel=r'$K$-point gap / $2\sqrt{3}\,t$', xlim=(-0.03, 1.03), ylim=(-0.04, 1.55),
           title=r'$O(R)$ model: flux law as $R\to0$')
    ax.legend(loc='upper center', ncol=2, handletextpad=0.3, columnspacing=1.2, handlelength=1.6, borderaxespad=0.2)
    for chi in (0.5, 1.0):
        t = csv(f'nonlinear_dirac_chi{chi:g}_N18.csv')
        P = M.params(0.0, 1 + chi)
        R = summ[f'{chi:g}_N18']['R0'] * t['R_over_R0']
        law = 2 * s3 * M.t_an(P) * R * np.sin(t['Theta'] / 3)
        ok = np.isfinite(t['split_upper'])
        bx.plot(t['Theta'][ok] / np.pi, (t['split_upper'] / law)[ok], 'o-' if chi == 0.5 else 's-', ms=3, lw=0.7, color=CHI_C[chi])
        j = np.where(ok)[0][-1]
        bx.text(t['Theta'][j] / np.pi + 0.006, (t['split_upper'] / law)[j], r'$\chi=%g$' % chi, color=CHI_C[chi], fontsize=7, va='center')
    bx.axhline(1, color='0.4', lw=0.8, ls='--')
    bx.text(0.005, 1.04, r'$O(R)$ law at the measured $R$', fontsize=7, color='0.3', va='bottom')
    bx.set(xlabel=r'$\Theta/\pi$', ylabel=r'upper gap / $O(R)$ law', xlim=(0, 0.33), ylim=(0, 2.9),
           title=r'Nonlinear equilibria: 2.4$\times$ at small $\Theta$')
    letter(ax, 'a', dx=-0.14); letter(bx, 'b', dx=-0.14)
    return fig


# ---------------------------------------------------------------- Fig. 4
def fig4():
    ws = np.load(DATA / 'wall_supercell.npz')
    P = M.params(0.0, 2.0)
    v = abs(M.c_slope(P)) / 2
    fig = plt.figure(figsize=(7.2, 5.1))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.0, 0.72], hspace=0.6, wspace=0.42)
    axa, axb, axc = [fig.add_subplot(gs[0, i]) for i in range(3)]
    axd = fig.add_subplot(gs[1, :])
    # (a) template layout across wall B: +Theta_h on the left, -Theta_h on the right
    a = 4 * np.pi / s3
    xs = np.linspace(-26, 26, 521); ys = np.linspace(0, 6 * a * s3 / 2 * 1.02, 400)
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    Thh = -(np.pi / 2) * np.tanh(X / 2.5)
    ph = sum(np.cos(g[0] * X + g[1] * Y + Thh / 3) for g in M.G)
    axa.contourf(xs, ys, ph.T, levels=[1.35, 3.1], colors=['0.25'])
    axa.contourf(xs, ys, ph.T, levels=[-3.1, -1.35], colors=['0.82'])
    axa.axvline(0, color=CB, lw=1.0, ls='--')
    axa.set_aspect('equal')
    axa.set(xlim=(-26, 26), ylim=(ys[0], ys[-1]), xlabel=r'$x - x_B$  ($1/k_c$)', ylabel=r'$y$  ($1/k_c$)', title='Template layout (top view)')
    axa.text(-13, ys[-1] * 1.03, r'$\Theta_h=+\pi/2$', ha='center', fontsize=7)
    axa.text(13, ys[-1] * 1.03, r'$\Theta_h=-\pi/2$', ha='center', fontsize=7)
    axa.set_title('Template layout (top view)', pad=14)
    axa.plot([], [], 's', color='0.25', ms=5, label=r'$p_h$ high')
    axa.plot([], [], 's', color='0.82', ms=5, label=r'$p_h$ low')
    axa.legend(loc='upper center', bbox_to_anchor=(0.5, -0.42), ncol=2, handletextpad=0.2, columnspacing=1.0)
    # (b) wall-mode dispersion, full O(R) supercell
    KY = 0.5 / s3
    bulk, r = ws['bulk_N32'], ws['fine_N32']
    axb.plot(bulk[:, 0] - KY, bulk[:, 1], '.', ms=1.4, color='0.78', mew=0)
    loc = np.maximum(r[:, 2], r[:, 3]) > 0.6
    A = loc & (r[:, 2] > r[:, 3]); B = loc & (r[:, 3] > r[:, 2])
    axb.plot(r[A, 0] - KY, r[A, 1], 'o', ms=2, color=CA, mew=0)
    axb.plot(r[B, 0] - KY, r[B, 1], '^', ms=2.3, color=CB, mew=0)
    axb.plot(float(ws['mode_ky']) - KY, float(ws['mode_w2']), 'o', ms=7, mfc='none', mec='k', mew=0.7)
    axb.set(xlim=(-0.06, 0.06), ylim=(0.1005, 0.1135), xlabel=r'$q_y = k_y - K_y$  ($k_c$)', ylabel=r'$\omega^2$  ($g k_c$)',
            title=r'Wall modes, $K$ valley')
    axb.text(0.03, 0.14, '● wall A', color=CA, fontsize=7, transform=axb.transAxes, va='top', bbox=dict(fc='w', ec='none', pad=0.6))
    axb.text(0.03, 0.07, '▲ wall B', color=CB, fontsize=7, transform=axb.transAxes, va='top', bbox=dict(fc='w', ec='none', pad=0.6))
    axb.text(0.97, 0.03, 'grey: bulk', color='0.35', fontsize=7, transform=axb.transAxes, ha='right', bbox=dict(fc='w', ec='none', pad=0.6))
    # (c) decay
    L40 = float(ws['L40']); x = ws['mode_x']
    dx = ((x - 3 * L40 / 4 + L40 / 2) % L40) - L40 / 2
    o = np.argsort(dx)
    xi_pred = v / float(ws['m_num'])
    xx = np.linspace(0, 200, 50)
    axc.semilogy(dx[o], ws['mode_prof'][o] / ws['mode_prof'].max(), color=CB, lw=0.8)
    axc.semilogy(xx, np.exp(-2 * xx / xi_pred), 'k--', lw=0.8)
    axc.semilogy(-xx, np.exp(-2 * xx / xi_pred), 'k--', lw=0.8, label=r'$e^{-2|x|/\xi}$, $\xi = v/m$')
    axc.set(xlim=(-200, 200), ylim=(1e-5, 8), xlabel=r'$x - x_B$  ($1/k_c$)', ylabel=r'$|\delta\zeta|^2$  ($y$ average)',
            title=r'$\xi_{\rm fit}=%.0f$,  $v/m=%.0f$' % (float(ws['mode_xi']), xi_pred))
    axc.legend(loc='upper center', borderaxespad=0.1)
    # (d) height map
    im = axd.pcolormesh(ws['map_x'], ws['map_y'], ws['map_re'].T, cmap='RdBu_r', vmin=-1, vmax=1, shading='auto', rasterized=True)
    axd.contour(ws['map_x'], ws['map_y'], ws['map_zeta0'].T, levels=[3.0], colors='k', linewidths=0.4)
    axd.set_aspect('equal')
    axd.set(xlabel=r'$x - x_B$  ($1/k_c$)', ylabel=r'$y$  ($1/k_c$)', title=r'Circled wall-B mode: Re $\delta\zeta$ on the spike pattern (contours: spike tips)')
    cb = fig.colorbar(im, ax=axd, fraction=0.02, pad=0.015)
    cb.set_label(r'Re $\delta\zeta$ (norm.)', fontsize=7); cb.ax.tick_params(labelsize=7)
    letter(axa, 'a', dy=1.16); letter(axb, 'b'); letter(axc, 'c'); letter(axd, 'd', dx=-0.06)
    return fig


FIGS = {'1': (fig1, 'fig1_patterns_bz.png'), '2': (fig2, 'fig2_bands.png'), '3': (fig3, 'fig3_gap_theta.png'), '4': (fig4, 'fig4_wall_modes.png')}
if __name__ == '__main__':
    for k in (sys.argv[1:] or list(FIGS)):
        f, name = FIGS[k]
        fig = f()
        fig.savefig(FIG / name)
        fig.savefig((FIG / name).with_suffix('.pdf'))  # vector copy for the manuscript (rasterized maps at 400 dpi)
        plt.close(fig)
        print('saved', FIG / name)
