"""Nonlinear Theta != 0 equilibria (template continuation) and their K-point levels.
Usage: python 09_nonlinear_theta.py CHI N NZ   (needs rosensweig_ld or RLD_SRC=<path to its src>)
For each template strength H: R_j, theta_j, Theta, tip height, the six K-point pattern levels with their C3 labels
(eigenvalue e^{2 pi i n/3} about the template's C3 centre; n = 0 singlet, n = +-1 the two members of a split doublet),
and (at Theta = 0) the K-point band slopes for the Dirac velocity and the KE-weighted <k^2> of the doublets.
-> data/nonlinear_theta_chi<CHI>_N<N>.npz and .csv"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA, write_csv
from wavecrystal import nonlinear as NL

chi, N, Nz = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rld_data = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2] / 'data'   # Paper I repo data/
kstar = json.loads((rld_data / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A = NL.A0 / kstar
Hmax = {0.5: 0.06, 1.0: 0.4}.get(chi, 0.3)
Hs = np.concatenate([[0.0], np.geomspace(1e-4, Hmax, 16)]) if len(sys.argv) < 5 else np.array([0.0] + [float(x) for x in sys.argv[4].split(',')])
t0 = time.time()
cf, tc, br = NL.template_branch(chi, N, Nz, A, Hs, verbose=True)
print(f'branch: {len(br)} states, {time.time() - t0:.0f}s', flush=True)
K = NL.k_point(A)
rows, levels = [], []
for rec in br:
    if rec['Theta'] > np.pi / 2 + 0.05:
        break
    bp = NL.BlochProblemC3v(cf, rec['h'], A)
    lam, z, dh = NL.herm_modes(bp, K)
    lab = np.round(np.angle(NL.c3_eigs(cf, dh[:, :6], K)) / (2 * np.pi / 3)).astype(int)   # C3 eigenvalue e^{2 pi i lab/3}
    levels.append(lam[:8])
    rows.append((rec['H'], rec['Theta'], *rec['R'], rec['tip'], rec['residual'], *lam[:6], *lab))
    print(f"H={rec['H']:.2e} Theta={rec['Theta']:.4f} K levels {np.round(lam[:6], 5)} C3 {lab}", flush=True)
# Theta = 0: band slopes near K (Dirac velocity) and <k^2>_KE of the six K states (skipped with 'noslope')
noslope = len(sys.argv) > 5 and sys.argv[5] == 'noslope'
bp0 = NL.BlochProblemC3v(cf, br[0]['h'], A)
lam0, z0, dh0 = NL.herm_modes(bp0, K)
m = np.fft.fftfreq(N) * N
best = []
for m1 in m:
    for m2 in m:
        cand = [cf.Bv @ np.array([m1 + k1 * N, m2 + k2 * N]) + K for k1 in (-1, 0, 1) for k2 in (-1, 0, 1)]
        best.append(min(cand, key=np.linalg.norm))
kv = np.array(best)
Fpw = np.exp(1j * cf.xy @ (kv - K).T) / N
k2 = []
for j in range(6):
    c = Fpw.conj().T @ dh0[:, j]
    p = np.abs(c) ** 2
    kn = np.linalg.norm(kv, axis=1)
    k2.append((p * kn).sum() / (p / kn).sum())
slopes = []
for d in ([] if noslope else [0.005, 0.01, 0.02]):
    for ang in [0.0, np.pi / 2]:
        q = K + d * np.array([np.cos(ang), np.sin(ang)])
        lam_d, _, _ = NL.herm_modes(bp0, q)
        slopes.append((d, ang, *lam_d[:6]))
np.savez_compressed(DATA / f'nonlinear_theta_chi{chi:g}_N{N}.npz', chi=chi, N=N, Nz=Nz, kstar=kstar, K=K,
                    rows=np.array(rows), k2_KE=np.array(k2), slopes=np.array(slopes), lam0=lam0[:8])
write_csv(DATA / f'nonlinear_theta_chi{chi:g}_N{N}.csv',
          ['H', 'Theta', 'R1', 'R2', 'R3', 'tip', 'residual', 'K0', 'K1', 'K2', 'K3', 'K4', 'K5', 'C3_0', 'C3_1', 'C3_2', 'C3_3', 'C3_4', 'C3_5'], rows)
print('<k^2>_KE / |K|^2 of the six K states:', np.round(np.array(k2) / (K @ K), 3))
print(f'done in {time.time() - t0:.0f}s')
