"""k_y-projected bulk bands of a nonlinear Theta != 0 equilibrium, for a wall along y (normal along G_1).

k_y is conserved along the wall, so a wall mode at k_y = K_y + q_y needs a gap in the union over k_x of the bulk
bands at that k_y. The k_x period is |G_1|; sigma_v (mirror containing G_1) times time reversal maps k_x -> -k_x at
fixed k_y, so k_x in [0, |G_1|/2] suffices. The line k_y = K_y passes through K (k_x = |G_1|/2) and through no
Gamma or K' point.
Usage: python 16_projected_gap.py CHI N NZ H QY1,QY2,... TAG [NKX]
-> data/projected_chi<CHI>_N<N>_<TAG>.npz : qy, kx (units of the solver, |G_1| = b), lam[qy, kx, 8], Theta, R
(about 15 s per point at N = 18; needs rosensweig_ld or RLD_SRC)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz, H = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
qys = [float(x) for x in sys.argv[5].split(',')]
tag = sys.argv[6]
nkx = int(sys.argv[7]) if len(sys.argv) > 7 else 21
rld = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2]
kstar = json.loads((rld / 'data' / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A = NL.A0 / kstar
Gs = NL.triad(A)
b = np.linalg.norm(Gs[0])
ex = Gs[0] / b
ey = np.array([-ex[1], ex[0]])
Kp = NL.k_point(A)
if Kp @ ey < 0:
    ey = -ey
assert abs(Kp @ ex - b / 2) < 1e-9 * b, 'K is not at k_x = b/2 in this frame'
t0 = time.time()
Hs = [0.0] + [h for h in np.geomspace(1e-4, 0.06, 16) if h < H * 0.999] + ([H] if H > 0 else [])
cf, tc, br = NL.template_branch(chi, N, Nz, A, Hs)
rec = br[-1]
bp = NL.BlochProblemC3v(cf, rec['h'], A)
kx = np.linspace(0, 0.5, nkx) * b
lam = np.zeros((len(qys), nkx, 8))
for i, qy in enumerate(qys):
    for j, x in enumerate(kx):
        k = x * ex + (Kp @ ey + qy * b) * ey
        lam[i, j] = NL.herm_modes(bp, k)[0][:8]
    print(f'qy={qy:+.3f}: band max/min over k_x', ' '.join(f'[{lam[i, :, n].min():.4f},{lam[i, :, n].max():.4f}]' for n in range(6)),
          f'{time.time() - t0:.0f}s', flush=True)
    np.savez_compressed(DATA / f'projected_chi{chi:g}_N{N}_{tag}.npz', qy=np.array(qys), kx=kx / b, lam=lam, done=i + 1,
                        Theta=rec['Theta'], R=rec['R'].mean(), kstar=kstar, b=b, H=H)
print(f'done in {time.time() - t0:.0f}s')
