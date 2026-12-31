"""K-point gaps of the full O(R) model against Theta (0..pi) for three amplitudes, normalized by 2 sqrt3 t.
-> data/gap_vs_theta.csv  (seconds)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import numpy as np
from _common import DATA, write_csv
from wavecrystal import model as M

P = M.params(0.0, 2.0)
rows = []
for R in (0.0005, 0.002, 0.01):
    norm = 2 * M.s3 * M.t_an(P) * R
    for Th in np.linspace(0, np.pi, 25):
        lo, mid, top = M.k_triplet(R, Th, P)
        rows.append((R, Th, (top - mid) / norm, (mid - lo) / norm, np.sin(Th / 3), np.sin((np.pi - Th) / 3)))
write_csv(DATA / 'gap_vs_theta.csv', ['kcR', 'Theta', 'gap_upper_norm', 'gap_lower_norm', 'law_upper', 'law_lower'], rows)
r = np.array(rows)
for R in (0.0005, 0.002, 0.01):
    s = r[r[:, 0] == R]
    print(f'kcR={R}: max |upper - law| = {np.abs(s[:, 2] - s[:, 4]).max():.4f}, max |lower - law| = {np.abs(s[:, 3] - s[:, 5]).max():.4f}')
