"""Valley Chern numbers of the three K bands vs Theta.
Three-wave model (k_cR = 0.002, disk 60 t/v) over Theta in (-0.95pi, 0.95pi), and the full O(R)
model at k_cR = 0.0005 (disk 10 t/v) for four Theta. -> data/valley_chern_3wave.csv, data/valley_chern_full.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M, chern as C

P = M.params(0.0, 2.0)
v = abs(M.c_slope(P)) / 2
rows = []
for Th in np.linspace(-0.95 * np.pi, 0.95 * np.pi, 39):
    if abs(Th) < 1e-9:      # Theta = 0 is gapless: Chern numbers undefined
        continue
    R = 0.002
    rs, Cr = C.chern_disk(R, Th, P, '3', rmax=60 * M.t_an(P) * R / v, nr=60, nphi=72)
    law = C.chern_law(Th)
    rows.append((Th, *Cr[-1], *law))
write_csv(DATA / 'valley_chern_3wave.csv', ['Theta', 'C_low', 'C_mid', 'C_top', 'law_low', 'law_mid', 'law_top'], rows)
dev = np.abs(np.array(rows)[:, 1:4] - np.array(rows)[:, 4:7]).max()
print('three-wave: max deviation from linear law =', dev)
rows = []
for Th in [np.pi / 12, np.pi / 4, np.pi / 2, 3 * np.pi / 4]:
    for R in [0.002, 0.001, 0.0005]:
        rs, Cr = C.chern_disk(R, Th, P, 'full', rmax=10 * M.t_an(P) * R / v, nr=30, nphi=60)
        rows.append((Th, R, *Cr[-1], *C.chern_law(Th)))
        print(f'full Theta={Th / np.pi:.3f}pi R={R}: {np.round(Cr[-1], 3)}')
write_csv(DATA / 'valley_chern_full.csv', ['Theta', 'kcR', 'C_low', 'C_mid', 'C_top', 'law_low', 'law_mid', 'law_top'], rows)
