"""Limit checks: Theta = pi re-degeneracy, Theta <-> pi - Theta correspondence of the two gaps,
beta -> 0 (kinematic coupling only: relative gap 3 k_cR sin(Theta/3)), and the beta dependence
of the O(R^2) correction of the K gap. -> data/limits_*.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M

P = M.params(0.0, 2.0)
rows = []
for R in [0.01, 0.002]:
    e = M.k_triplet(R, np.pi, P)
    rows.append((R, *(e - M.kap * M.Lk(M.kap, P)) / (M.t_an(P) * R), e[1] - e[0]))
write_csv(DATA / 'limits_theta_pi.csv', ['kcR', 'E0_over_t', 'E1_over_t', 'E2_over_t', 'E1_minus_E0'], rows)

rows = []
for Th in [np.pi / 6, np.pi / 3, np.pi / 2, 2 * np.pi / 3, 5 * np.pi / 6]:
    for R in [0.01, 0.005, 0.0025, 0.002]:
        a = M.k_triplet(R, Th, P)
        b = M.k_triplet(R, np.pi - Th, P)
        up, lo = M.gaps_analytic(R, Th, P)
        rows.append((Th, R, (a[2] - a[1]) / up, (a[1] - a[0]) / lo, ((a[1] - a[0]) - (b[2] - b[1])) / lo))
write_csv(DATA / 'limits_gaps_duality.csv', ['Theta', 'kcR', 'up_ratio', 'low_ratio', 'duality_asym'], rows)

rows = []
for eps in [-0.02, 0.0, 0.05, 0.10]:
    Pb = M.params(eps, beta=0.0)
    w0 = M.kap * M.Lk(M.kap, Pb)
    for R in [0.004, 0.002, 0.001, 0.0005]:
        e = M.k_triplet(R, np.pi / 6, Pb)
        rows.append((eps, R, (e[2] - e[1]) / w0 / (3 * R * np.sin(np.pi / 18))))
write_csv(DATA / 'limits_beta0.csv', ['eps', 'kcR', 'ratio_to_3kR_sin'], rows)

rows = []
for b in np.linspace(0, 1, 11):
    Pb = M.params(0.0, beta=b)
    r = []
    for R in [0.002, 0.001]:
        e = M.k_triplet(R, np.pi / 6, Pb)
        r.append((e[2] - e[1]) / M.gaps_analytic(R, np.pi / 6, Pb)[0])
    rows.append((b, r[0], r[1], (r[1] - 1) / 0.001))
    print(f'beta={b:.2f}: O(R^2) slope {(r[1] - 1) / 0.001:+.1f}')
write_csv(DATA / 'limits_beta_correction.csv', ['beta', 'ratio_kR0.002', 'ratio_kR0.001', 'slope_per_kR'], rows)
