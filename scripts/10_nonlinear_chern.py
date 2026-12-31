"""Valley Chern numbers of the six K-point pattern bands of a nonlinear Theta != 0 equilibrium.
Usage: python 10_nonlinear_chern.py CHI N NZ H [r1,r2,r3] [NPHI]
Berry curvature summed over plaquettes of a polar grid around K (Fukui-Hatsugai-Suzuki) with the
orthonormal grid-basis vectors of G^1/2 K G^1/2 (q-independent basis). Single bands and the
two triplet groups (non-Abelian, determinant of the overlap matrix) are reported.
-> data/nonlinear_chern_chi<CHI>_N<N>_H<H>.npz"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz, H = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
radii = [float(x) for x in sys.argv[5].split(',')] if len(sys.argv) > 5 else [0.03, 0.06, 0.12]
nphi = int(sys.argv[6]) if len(sys.argv) > 6 else 16
rld_data = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2] / 'data'
kstar = json.loads((rld_data / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A = NL.A0 / kstar
t0 = time.time()
cf, tc, br = NL.template_branch(chi, N, Nz, A, np.unique(np.r_[0.0, np.geomspace(1e-4, H, 8)]))
rec = br[-1]
assert abs(rec['H'] - H) < 1e-12 * max(1, H), 'continuation stopped early'
print(f"H={H:.3e}: Theta={rec['Theta']:.4f}, R={rec['R'].mean():.4f}", flush=True)
bp = NL.BlochProblemC3v(cf, rec['h'], A)
K = NL.k_point(A)
rs = np.r_[0.0, radii]
ph = np.linspace(0, 2 * np.pi, nphi + 1)[:-1]
Z = {}
lam_c, z_c, _ = NL.herm_modes(bp, K)
for i, r in enumerate(rs):
    for j, p in enumerate(ph):
        if i == 0:
            Z[(0, j)] = z_c[:, :6]
            continue
        lam, z, _ = NL.herm_modes(bp, K + r * np.array([np.cos(p), np.sin(p)]))
        Z[(i, j)] = z[:, :6]
    print(f'ring r={r:.3f} done ({time.time() - t0:.0f}s)', flush=True)
groups = {'b0': [0], 'b1': [1], 'b2': [2], 'b3': [3], 'b4': [4], 'b5': [5], 'low3': [0, 1, 2], 'up3': [3, 4, 5],
          'up_pair_lower': [3], 'b12': [1, 2], 'b34': [3, 4], 'b45': [4, 5], 'b01': [0, 1]}


def link(a, b, idx):
    return np.linalg.det(a[:, idx].conj().T @ b[:, idx])


C = {g: np.zeros(len(rs)) for g in groups}
for i in range(len(rs) - 1):
    ring = {g: 0.0 for g in groups}
    for j in range(nphi):
        jj = (j + 1) % nphi
        a, b, c, d = Z[(i, j)], Z[(i + 1, j)], Z[(i + 1, jj)], Z[(i, jj)]
        for g, idx in groups.items():
            ring[g] += np.angle(link(a, b, idx) * link(b, c, idx) * link(c, d, idx) * link(d, a, idx))
    for g in groups:
        C[g][i + 1] = C[g][i] + ring[g] / (2 * np.pi)
for g in groups:
    print(f'{g:14s}', np.round(C[g], 3))
np.savez_compressed(DATA / f'nonlinear_chern_chi{chi:g}_N{N}_H{H:.3g}.npz', chi=chi, N=N, H=H, Theta=rec['Theta'],
                    R=rec['R'], radii=rs, lamK=lam_c[:6], **{f'C_{g}': C[g] for g in groups})
print(f'done in {time.time() - t0:.0f}s')
