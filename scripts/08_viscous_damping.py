"""Viscous damping of the wall modes.
Q_top = (propagation length)/(mode width) = (half Dirac gap in omega)/Gamma,  Gamma = 2 nu <k^2>,
<k^2> = kappa^2 at leading order. Also the wall-mode group velocity (envelope) and the kinetic-energy-weighted
<k^2> of mid-gap wall modes in the full model. -> data/viscous_damping.csv, data/wall_mode_k2.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M, supercell as SC, amplitude as A

P = M.params(0.0, 2.0)
R = 0.01
gam = 3 * P['beta'] * (1 + P['eps'])
Th_inf = A.theta_reduced(2 * gam * R ** 2 * 3.3, gam, R, np.pi / 2)
w0 = np.sqrt(M.kap * M.Lk(M.kap, P))


def nu_tilde(eta, rho=1200., sigma=0.03, g=9.81):
    kc = np.sqrt(rho * g / sigma)
    return eta / rho * kc ** 2 / np.sqrt(g * kc)


def Q_top(kR, Theta, nt):
    m = M.s3 * M.t_an(P) * kR * np.sin(Theta / 3)
    return (m / (2 * w0)) / (2 * nt * M.kap ** 2)


rows = []
for eta in [2e-3, 5e-3, 10e-3]:
    nt = nu_tilde(eta)
    for kR in [0.01, 0.05, 0.1, 0.2, 0.3]:
        rows.append((eta, nt, kR, Q_top(kR, Th_inf, nt), Q_top(kR, np.pi / 2, nt)))
write_csv(DATA / 'viscous_damping.csv', ['eta_Pa_s', 'nu_tilde', 'kcR', 'Q_top_Theta_sstar', 'Q_top_Theta_pi2'], rows)

# kinetic-energy-weighted <k^2> of mid-gap wall modes (full model, N = 56, natural wall width 3.5)
trip = M.k_triplet(R, Th_inf, P)
mid = (trip[1] + trip[2]) / 2
sc = SC.Supercell(56, 1.8)
sc.set_pattern(R, SC.wall_profile(sc.L, Th_inf, 3.5))
KY = 0.5 / M.s3
rows = []
for ky in KY + np.linspace(-0.004, 0.004, 9):
    e, dz, I, kv, _ = sc.solve(ky, P, window=(trip[1], trip[2]))
    x, pr = sc.profile(dz, I, nx=2048)
    wA, wB = SC.wall_weights(x, pr, sc.L, frac=4)
    kn = np.linalg.norm(kv, axis=1)
    for j in range(len(e)):
        p2 = np.abs(dz[:, j]) ** 2
        rows.append((ky, e[j], wA[j], wB[j], (p2 * kn).sum() / (p2 / kn).sum() / M.kap ** 2))
write_csv(DATA / 'wall_mode_k2.csv', ['ky', 'w2', 'wA', 'wB', 'k2KE_over_kappa2'], rows)
r = np.array(rows)
edge = r[np.maximum(r[:, 2], r[:, 3]) > 0.8]
print('median <k^2>_KE/kappa^2: wall modes', np.median(edge[:, 4]), ' bulk-like', np.median(r[np.maximum(r[:, 2], r[:, 3]) < 0.6, 4]))
