"""K-point Dirac gap of the O(R) model vs 2 sqrt3 t sin(Theta/3) (Theta = pi/6, mu_r = 2, eps = 0).
Reproduces the derivation note's table (1.116, 1.060, 1.030, 1.015). -> data/k_gap_check.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M

P = M.params(0.0, 2.0)
rows = []
for R in [0.004, 0.002, 0.001, 0.0005]:
    e = M.k_triplet(R, np.pi / 6, P)
    up_an, _ = M.gaps_analytic(R, np.pi / 6, P)
    rows.append((R, e[0], e[1], e[2], (e[2] - e[1]) / up_an))
    print(f'k_cR={R}: gap ratio {(e[2] - e[1]) / up_an:.4f}')
write_csv(DATA / 'k_gap_check.csv', ['kcR', 'E_low', 'E_mid', 'E_top', 'gap_ratio'], rows)
