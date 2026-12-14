"""Figures from data/ (run scripts 01-08 first). Plain matplotlib; full page width 7.2 in.
fig_theta_wall_valley.png   valley Chern law, envelope and full wall spectra, wall-mode decay and height map
fig_limits_template.png     beta origin of the O(R^2) correction, Theta susceptibility, gap optimum s*
fig_wall_profile_damping.png  gradient stiffness vs orientation, wall profiles, topological quality factor
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from _common import DATA, FIG
from wavecrystal import model as M

plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'xtick.labelsize': 7,
                     'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False,
                     'axes.spines.right': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight',
                     'legend.frameon': False, 'axes.titlelocation': 'left', 'pdf.fonttype': 42})
CA, CB = '#B2182B', '#2166AC'
BAND_C = ['#4D4D4D', '#1B7837', '#762A83']
BAND_LS = [':', '-', '--']


def csv(name):
    return np.genfromtxt(DATA / name, delimiter=',', names=True, dtype=None, encoding=None)


def letter(ax, l):
    ax.text(-0.18, 1.04, l, transform=ax.transAxes, fontweight='bold', fontsize=10, va='bottom')


def fig_theta_wall_valley():
    P = M.params(0.0, 2.0)
    v = abs(M.c_slope(P)) / 2
    c3 = csv('valley_chern_3wave.csv')
    cf = csv('valley_chern_full.csv')
    cf = cf[cf['kcR'] == 0.0005]
    env = np.load(DATA / 'envelope_walls.npz')
    ws = np.load(DATA / 'wall_supercell.npz')
    fig = plt.figure(figsize=(7.2, 5.0))
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.05, 0.8], hspace=0.62, wspace=0.45)
    axa, axb, axc = [fig.add_subplot(gs[0, i]) for i in range(3)]
    axd = fig.add_subplot(gs[1, 0])
    axe = fig.add_subplot(gs[1, 1:])
    Tl = np.linspace(-1, 1, 401) * np.pi
    Tl = Tl[np.abs(Tl) > 1e-9]
    law = [Tl / 2 / np.pi, 0.5 * np.sign(Tl) - Tl / np.pi, -0.5 * np.sign(Tl) + Tl / 2 / np.pi]
    for n, nm in enumerate(['low', 'mid', 'top']):
        for sg in [-1, 1]:
            mm = np.sign(Tl) == sg
            axa.plot(Tl[mm] / np.pi, law[n][mm], ls=BAND_LS[n], color=BAND_C[n], lw=1.2)
        axa.plot(c3['Theta'][::2] / np.pi, c3['C_' + nm][::2], 'o', ms=3, mfc='white', mec=BAND_C[n], mew=0.8)
        axa.plot(cf['Theta'] / np.pi, cf['C_' + nm], 's', ms=3, color=BAND_C[n])
    axa.text(0.55, 0.10, 'lowest', color=BAND_C[0], fontsize=7)
    axa.text(0.22, -0.56, 'middle', color=BAND_C[1], fontsize=7)
    axa.text(-0.75, 0.40, 'top', color=BAND_C[2], fontsize=7)
    axa.axhline(0, color='0.7', lw=0.5)
    axa.plot([], [], 'o', ms=3, mfc='white', mec='k', label='three-wave')
    axa.plot([], [], 's', ms=3, color='k', label='full O(R)')
    axa.legend(loc='upper left', ncol=2, handletextpad=0.2, columnspacing=0.6, borderaxespad=0.1)
    axa.set(ylim=(-0.62, 0.85), xlim=(-1, 1), xlabel='Θ / π', ylabel='valley Chern number C_K', title='C_K is linear in Θ')
    rows, be = env['zero_pi2_w10'], env['bulk_zero_pi2_w10']
    for n in range(3):
        axb.fill_between(be[:, 0], be[:, 1 + n], be[:, 4 + n], color='0.88', lw=0)
    loc = np.maximum(rows[:, 2], rows[:, 3]) > 0.6
    A = loc & (rows[:, 2] > rows[:, 3])
    B = loc & (rows[:, 3] > rows[:, 2])
    axb.plot(rows[A, 0], rows[A, 1], 'o', ms=1.6, color=CA, mew=0)
    axb.plot(rows[B, 0], rows[B, 1], '^', ms=1.8, color=CB, mew=0)
    axb.text(0.020, 0.1043, '● wall A', color=CA, fontsize=7)
    axb.text(0.020, 0.1022, '▲ wall B', color=CB, fontsize=7)
    axb.set(xlim=(-0.06, 0.06), ylim=(0.1005, 0.1135), xlabel='q_y = k_y − K_y  (k_c)', ylabel='ω²  (g k_c)', title='Envelope, K valley')
    KY = 0.5 / M.s3
    bulk, r = ws['bulk_N32'], ws['fine_N32']
    axc.plot(bulk[:, 0] - KY, bulk[:, 1], '.', ms=1.2, color='0.75', mew=0)
    loc = np.maximum(r[:, 2], r[:, 3]) > 0.6
    A = loc & (r[:, 2] > r[:, 3])
    B = loc & (r[:, 3] > r[:, 2])
    axc.plot(r[A, 0] - KY, r[A, 1], 'o', ms=1.8, color=CA, mew=0)
    axc.plot(r[B, 0] - KY, r[B, 1], '^', ms=2, color=CB, mew=0)
    axc.set(xlim=(-0.06, 0.06), ylim=(0.1005, 0.1135), xlabel='q_y  (k_c)', title='Full O(R) supercell')
    L40 = float(ws['L40'])
    x = ws['mode_x']
    dx = ((x - 3 * L40 / 4 + L40 / 2) % L40) - L40 / 2
    o = np.argsort(dx)
    xi_pred = v / float(ws['m_num'])
    xx = np.linspace(0, 200, 50)
    axd.semilogy(dx[o], ws['mode_prof'][o] / ws['mode_prof'].max(), color=CB, lw=0.8)
    axd.semilogy(xx, np.exp(-2 * xx / xi_pred), 'k--', lw=0.8)
    axd.semilogy(-xx, np.exp(-2 * xx / xi_pred), 'k--', lw=0.8)
    axd.set(xlim=(-200, 200), ylim=(1e-5, 3), xlabel='x − x_B  (1/k_c)', ylabel='|δζ|²  (y-avg.)',
            title=f'ξ = {float(ws["mode_xi"]):.0f} vs v/m = {xi_pred:.0f}')
    im = axe.pcolormesh(ws['map_x'], ws['map_y'], ws['map_re'].T, cmap='RdBu_r', vmin=-1, vmax=1, shading='auto', rasterized=True)
    axe.contour(ws['map_x'], ws['map_y'], ws['map_zeta0'].T, levels=[3.0], colors='k', linewidths=0.4)
    axe.set_aspect('equal')
    axe.set(xlabel='x − x_B  (1/k_c)', ylabel='y  (1/k_c)', title='Wall-B mode Re δζ on the spike pattern')
    cb = fig.colorbar(im, ax=axe, fraction=0.02, pad=0.015)
    cb.set_label('Re δζ', fontsize=7)
    cb.ax.tick_params(labelsize=7)
    for ax, l in zip([axa, axb, axc, axd, axe], 'abcde'):
        letter(ax, l)
    return fig


def fig_limits_template():
    bc = csv('limits_beta_correction.csv')
    ts = csv('theta_susceptibility.csv')
    gu = csv('gap_universal.csv')
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4))
    plt.subplots_adjust(wspace=0.5)
    ax = axs[0]
    ax.plot(bc['beta'], bc['slope_per_kR'], 'o-', color=CB, ms=3, lw=1)
    ax.set(xlabel='magnetic Atwood number β', ylabel='O(R²) slope of gap ratio  (per k_cR)', title='Large correction is magnetic')
    ax.margins(0.05)
    ax = axs[1]
    eps, beta = 0.02, 1 / 3
    gam = 3 * beta * (1 + eps)
    R0 = ts['R'][0]
    Hs = np.logspace(-5, -1.3, 100)
    from wavecrystal import amplitude as A
    ax.loglog(Hs, [A.theta_reduced(H, gam, R0, np.pi / 2) for H in Hs], '-', color='0.3', lw=1, label='reduced relation')
    ax.loglog(Hs, Hs * np.sin(np.pi / 6) / (2 * gam * R0 ** 2), '--', color='0.3', lw=0.8, label='linear (II-4)')
    ax.loglog(ts['H'], ts['Theta_full'], 'o', ms=3, color=CA, label='full minimum')
    ax.set(xlabel='template strength H', ylabel='triple phase Θ', title='Θ follows h_B/(2γR³)')
    ax.legend(loc='upper left')
    ax = axs[2]
    ax.loglog(gu['s'], gu['f'], '-', color='#1B7837', lw=1.2, label='full Θ(s)')
    ax.loglog(gu['s'], gu['s'] ** 0.5 / 6, '--', color='0.4', lw=0.8, label='linear (II-5)')
    j = np.argmax(gu['f'])
    ax.plot(gu['s'][j], gu['f'][j], 'o', ms=4, color='#1B7837')
    ax.annotate(f's* = {gu["s"][j]:.1f}', (gu['s'][j], gu['f'][j]), xytext=(gu['s'][j] * 8, gu['f'][j] * 1.6), fontsize=7,
                arrowprops=dict(arrowstyle='-', lw=0.5))
    ax.set(ylim=(1e-3, 0.6), xlim=(1e-3, 1e3), xlabel='s = H / (2γR²)   (small R →)', ylabel='Δ_D / [2√3 τ (H/2γ)^½]',
           title='Gap peaks at s* (Θ_h = π/2)')
    ax.legend(loc='lower right')
    for a, l in zip(axs, 'abc'):
        letter(a, l)
    return fig


def fig_wall_profile_damping():
    st = csv('wall_stiffness.csv')
    wp = np.load(DATA / 'wall_profiles.npz')
    vd = csv('viscous_damping.csv')
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4))
    plt.subplots_adjust(wspace=0.6)
    ax = axs[0]
    ph = np.linspace(0, 90, 361)
    ax.plot(ph, np.cos(3 * np.radians(ph)) ** 2, '-', color=CB, lw=1.2, label='u relaxed: cos² 3φ')
    ax.plot(st['phi_deg'], st['relaxed_numeric'], 'o', ms=3, mfc='white', mec=CB, mew=0.8, label='numeric min over u')
    ax.axhline(1.5, color='0.4', ls='--', lw=0.8)
    ax.text(45, 1.56, 'u pinned (rigid pure B): 3/2', ha='center', fontsize=7, color='0.3')
    ax.set(xlabel='wall normal angle φ from G₁ (deg)', ylabel='gradient stiffness / R²(Θ′/3)²', ylim=(-0.05, 1.8), xlim=(0, 90),
           xticks=[0, 30, 60, 90], title='Wall cost vs orientation')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, 0.80))
    ax = axs[1]
    Ti = float(wp['Theta_inf'])
    for deg, ls in [(0, '-'), (30, '--')]:
        ax.plot(wp[f's_{deg}'], wp[f'Theta_{deg}'] / Ti, ls, color='k', lw=1, label=f'φ = {deg}°')
    P = M.params(0.0, 2.0)
    xi = abs(M.c_slope(P)) / 2 / (M.s3 * M.t_an(P) * 0.01 * np.sin(Ti / 3))
    ax.annotate('', xy=(xi / 2, 0.55), xytext=(-xi / 2, 0.55), arrowprops=dict(arrowstyle='<->', lw=0.8, color=CB))
    ax.text(-58, 0.66, f'edge mode\nξ = {xi:.0f}', ha='left', va='bottom', fontsize=7, color=CB)
    ax.set(xlim=(-60, 60), ylim=(-1.1, 1.1), xlabel='distance from template step (1/k_c)', ylabel='Θ / Θ_∞',
           title='Template walls are sharp')
    ax.legend(loc='center right', bbox_to_anchor=(1.04, 0.38), handlelength=1.5)
    ax = axs[2]
    cols = {0.002: '#2166AC', 0.005: '#1B7837', 0.01: '#B2182B'}
    for eta in [0.002, 0.005, 0.01]:
        d = vd[np.isclose(vd['eta_Pa_s'], eta)]
        kR = np.logspace(-2, np.log10(0.3), 50)
        Q = d['Q_top_Theta_pi2'][0] * kR / d['kcR'][0]
        ax.loglog(kR[kR <= 0.05], Q[kR <= 0.05], '-', color=cols[eta], lw=1.2)
        ax.loglog(kR[kR >= 0.05], Q[kR >= 0.05], ':', color=cols[eta], lw=1.2)
        ax.text(0.31, Q[-1], f'{eta * 1e3:.0f} mPa·s', color=cols[eta], fontsize=7, va='center')
    ax.axhline(1, color='0.5', lw=0.6)
    ax.set(xlabel='spike amplitude k_cR', ylabel='Q_top = ℓ_damp / ξ', title='Wall modes need Q_top > 1')
    for a, l in zip(axs, 'abc'):
        letter(a, l)
    return fig


if __name__ == '__main__':
    for name, f in [('fig_theta_wall_valley', fig_theta_wall_valley), ('fig_limits_template', fig_limits_template),
                    ('fig_wall_profile_damping', fig_wall_profile_damping)]:
        fig = f()
        fig.savefig(FIG / f'{name}.png')
        plt.close(fig)
        print('wrote', name)
