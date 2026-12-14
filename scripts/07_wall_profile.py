"""Theta-wall profile from the phase-gradient energy and a template step.
(i) relaxed gradient stiffness cos^2(3 phi) (analytic vs numeric),
(ii) 1D phase-field walls (k_cR = 0.01, mu_r = 2, Theta_h = pi/2) vs orientation phi at s* = 3.3,
(iii) width and anisotropy vs template strength s (phi = 0, 30 deg).
-> data/wall_stiffness.csv, data/wall_profiles.npz, data/wall_vs_s.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M, wall as W, amplitude as A

rows = [(d, W.grad_stiffness_relaxed(np.radians(d)), W.grad_stiffness_numeric(np.radians(d)), (W.cvec(np.radians(d)) ** 2).sum())
        for d in range(0, 91, 5)]
write_csv(DATA / 'wall_stiffness.csv', ['phi_deg', 'relaxed_analytic', 'relaxed_numeric', 'rigid_pureB'], rows)

P = M.params(0.0, 2.0)
R = 0.01
gam = 3 * P['beta'] * (1 + P['eps'])
Th_h = np.pi / 2


def width(w, Ti):
    Th, s = w['Theta'], w['s']
    return (s[np.argmin(abs(Th - 0.76 * Ti))] - s[np.argmin(abs(Th + 0.76 * Ti))]) / 2


H = 2 * gam * R ** 2 * 3.3
Ti = A.theta_reduced(H, gam, R, Th_h)
out = dict(Theta_inf=Ti, H=H)
summ = []
for deg in [0, 10, 20, 25, 28, 30]:
    w = W.phase_wall(R, gam, H, Th_h, np.radians(deg), S=200.0, ds=0.5)
    ell = W.linear_decay_lengths(R, gam, H, Ti, Th_h, np.radians(deg))
    out[f's_{deg}'] = w['s']
    out[f'Theta_{deg}'] = w['Theta']
    out[f'u_{deg}'] = w['u']
    summ.append((deg, width(w, Ti), w['E'], *np.pad(ell, (0, 3 - len(ell)))))
    print(f'phi={deg}: width={width(w, Ti):.2f}, E={w["E"]:.3e}, decay lengths {np.round(ell, 2)}')
np.savez_compressed(DATA / 'wall_profiles.npz', **out)
write_csv(DATA / 'wall_vs_phi.csv', ['phi_deg', 'tanh_width', 'E_wall', 'ell1', 'ell2', 'ell3'], summ)
rows = []
for s_ in [1, 3.3, 10, 30]:
    H = 2 * gam * R ** 2 * s_
    Ti = A.theta_reduced(H, gam, R, Th_h)
    w0 = W.phase_wall(R, gam, H, Th_h, 0.0, S=200.0, ds=0.5)
    w30 = W.phase_wall(R, gam, H, Th_h, np.radians(30), S=200.0, ds=0.5)
    rows.append((s_, Ti, width(w0, Ti), width(w30, Ti), w30['E'] / w0['E']))
write_csv(DATA / 'wall_vs_s.csv', ['s', 'Theta_inf', 'width_phi0', 'width_phi30', 'E30_over_E0'], rows)
