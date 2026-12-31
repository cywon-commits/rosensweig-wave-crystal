"""Band structure along Gamma-M-K-Gamma.
  python 14_band_path.py orm                -> data/bands_path_orm.npz
      full O(R) plane-wave model, k_cR = 0.01, mu_r = 2, eps = 0, Theta = 0 and pi/2 (seconds)
  python 14_band_path.py nl CHI N NZ H      -> data/bands_path_nl_chi<CHI>_N<N>.npz
      nonlinear equilibria of Paper I's solver without template (Theta = 0) and with template strength H
      (about 15 s per q point at N = 18; needs rosensweig_ld or RLD_SRC)
Each file: s (path length), q (points), ticks (Gamma, M, K, Gamma), lam_<tag> (lowest omega^2 per q)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import model as M


def path(Mp, Kp, n=(40, 24, 46), eps=0.0):
    pts = [np.zeros(2), Mp, Kp, np.zeros(2)]
    q, s, ticks = [], [], [0.0]
    for (a, b), m in zip(zip(pts[:-1], pts[1:]), n):
        t = np.linspace(0, 1, m, endpoint=False)
        q += [a + (b - a) * x for x in t]
        s += list(ticks[-1] + t * np.linalg.norm(b - a))
        ticks.append(ticks[-1] + np.linalg.norm(b - a))
    q.append(pts[-1]); s.append(ticks[-1])
    q = np.array(q)
    if eps:                                    # keep off the exact Gamma point (Goldstone modes)
        for i in (0, -1):
            q[i] = q[i] + eps * (q[1] - q[0] if i == 0 else q[-2] - q[-1]) / np.linalg.norm(q[1] - q[0])
    return q, np.array(s), np.array(ticks)


mode = sys.argv[1]
if mode == 'orm':
    P = M.params(0.0, 2.0)
    R = 0.01
    q, s, ticks = path(np.array([0.5, 0.0]), M.Kpt)
    out = dict(q=q, s=s, ticks=ticks, R=R, mur=2.0)
    for tag, Th in (('0', 0.0), ('pi2', np.pi / 2)):
        lam = []
        for k in q:
            I, kv = M.prim_basis(k)
            H, _, _ = M.herm_from_GU(kv, M.prim_Z(I, R, Th), P)
            lam.append(np.linalg.eigvalsh(H)[:12])
        out['lam_' + tag] = np.array(lam)
    # zoom at K: fine scan across the triplet
    dq = np.linspace(-0.08, 0.08, 161)
    out['zoom_dq'] = dq
    for tag, Th in (('0', 0.0), ('pi2', np.pi / 2)):
        lam = []
        for d in dq:                           # along M-K-(beyond): k = K + d * y
            k = M.Kpt + np.array([0.0, d])
            I, kv = M.prim_basis(k)
            H, _, _ = M.herm_from_GU(kv, M.prim_Z(I, R, Th), P)
            lam.append(np.linalg.eigvalsh(H)[:12])
        out['zoom_' + tag] = np.array(lam)
    np.savez_compressed(DATA / 'bands_path_orm.npz', **out)
    print('saved bands_path_orm.npz')
else:
    from wavecrystal import nonlinear as NL
    chi, N, Nz, H = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    rld = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2]
    kstar = json.loads((rld / 'data' / 'hex_elastic.json').read_text())[str(chi)]['kstar']
    A = NL.A0 / kstar
    Gs = NL.triad(A)
    Kp = NL.k_point(A)
    q, s, ticks = path(Gs[0] / 2, Kp, n=(14, 8, 16), eps=2e-3)
    t0 = time.time()
    Hs = [0.0] + [h for h in np.geomspace(1e-4, 0.06, 16) if h < H * 0.999] + [H]
    cf, tc, br = NL.template_branch(chi, N, Nz, A, Hs)
    assert abs(br[-1]['H'] - H) < 1e-12, 'continuation did not reach H'
    out = dict(q=q, s=s, ticks=ticks, chi=chi, N=N, kstar=kstar, H=H)
    for tag, rec in (('0', br[0]), ('H', br[-1])):
        bp = NL.BlochProblemC3v(cf, rec['h'], A)
        lam = []
        for k in q:
            lam.append(NL.herm_modes(bp, k)[0][:10])
            print(tag, len(lam), np.round(lam[-1][:6], 4), f'{time.time() - t0:.0f}s', flush=True)
        out['lam_' + tag] = np.array(lam)
        out['Theta_' + tag], out['R_' + tag], out['h_' + tag] = rec['Theta'], rec['R'].mean(), rec['h']
        np.savez_compressed(DATA / f'bands_path_nl_chi{chi:g}_N{N}.npz', **out)
    print(f'done in {time.time() - t0:.0f}s')
