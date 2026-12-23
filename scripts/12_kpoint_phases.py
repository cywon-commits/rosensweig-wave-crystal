"""Bond phases of the exact two-triplet K-point theory on nonlinear Theta != 0 equilibria.

The Bloch problem K u = omega^2 M u (M = G^-1) at K is reduced exactly to the six plane waves
a_i (|k| = |b|/sqrt3) and b_i = -2 a_i by the Schur complement of rld scripts/kpoint_theory.py, linearized at
the centre E0 of each group of three levels. With the template's C3 centre at the origin the reduced K_eff, M_eff
are C3-circulant with complex bonds:
    s_a = X[a_i, a_{i+1}],  s_b = X[b_i, b_{i+1}],  c+ = X[a_i, b_{i+1}],  c- = X[a_i, b_{i-1}],  c' = X[a_i, b_i].
In the C3 sector m (eigenvalue e^{2 pi i m/3}) the 2x2 pencil is
    [[k_a + 2 Re(s_a w^m), c' + c+ w^m + c- w^-m], [ . , k_b + 2 Re(s_b w^m)]],  w = e^{2 pi i/3},
and the doublet splitting is the difference between the m = +1 and m = -1 levels. Writing each bond as
|x| e^{i phi_x}, the phases are compared with the leading-order (product-rule) values that the 6.4 formula assumes.
Usage: python 12_kpoint_phases.py CHI N NZ H1,H2,...  -> data/kpoint_phases_chi<CHI>_N<N>.json
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
Hs = [float(x) for x in sys.argv[4].split(',')]
rld = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2]
sys.path.insert(0, str(rld / 'scripts'))
import kpoint_theory as KT  # noqa: E402
kstar = json.loads((rld / 'data' / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A = NL.A0 / kstar
Kq = NL.k_point(A)
w = np.exp(2j * np.pi / 3)


def bonds(X, P):
    a, b = P[:3], P[3:]
    g = lambda i, j: np.mean([X[a[k] if i == 'a' else b[k], (a if j[0] == 'a' else b)[(k + j[1]) % 3]] for k in range(3)])
    spread = np.std([X[a[k], a[(k + 1) % 3]] for k in range(3)])
    return dict(k_a=np.mean([X[i, i] for i in a]).real, k_b=np.mean([X[i, i] for i in b]).real,
                s_a=g('a', ('a', 1)), s_b=g('b', ('b', 1)), cp=g('a', ('b', 0)), cplus=g('a', ('b', 1)),
                cminus=g('a', ('b', 2)), spread=float(spread))


def sector(pK, pM, m):
    def blk(p):
        x = np.array([[p['k_a'] + 2 * (p['s_a'] * w ** m).real, p['cp'] + p['cplus'] * w ** m + p['cminus'] * w ** (-m)],
                      [0, p['k_b'] + 2 * (p['s_b'] * w ** m).real]], complex)
        x[1, 0] = np.conj(x[0, 1])
        return x
    return np.sort(np.linalg.eigvals(np.linalg.solve(blk(pM), blk(pK))).real)


def strip(p, keep):
    """Same moduli, phases kept only for the bonds in keep (others made real with the sign of their real part)."""
    q = dict(p)
    for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus'):
        if k not in keep:
            q[k] = np.sign(p[k].real) * abs(p[k])
    if 'cplus' not in keep:      # c+ and c- share one modulus at Theta = 0
        pass
    return q


t0 = time.time()
cf, tc, br = NL.template_branch(chi, N, Nz, A, [0.0] + Hs)
F, kv = KT.plane_waves(cf, Kq)
P = list(sum(KT.triplets(kv, np.linalg.norm(cf.Bv[:, 0])), []))
out = []
for rec in br:
    bp = NL.BlochProblemC3v(cf, rec['h'], A)
    K = KT.herm(F.conj().T @ KT.herm(bp.hessian(Kq)) @ F)
    G = KT.herm(F.conj().T @ KT.herm(bp.dtn(Kq)) @ F)
    M = np.linalg.inv(G)
    lev = np.sort(np.linalg.eigvals(G @ K).real)[:6]
    row = dict(H=rec['H'], Theta=rec['Theta'], R=float(rec['R'].mean()), levels=lev.tolist())
    for tag, E0 in (('low', lev[:3].mean()), ('up', lev[3:6].mean())):
        Ke, Me = KT.reduce6(K, M, P, E0)
        pK, pM = bonds(Ke, list(range(6))), bonds(Me, list(range(6)))
        lp, lm = sector(pK, pM, 1), sector(pK, pM, -1)
        i = 0 if tag == 'low' else 1
        split = lp[i] - lm[i]                                  # lambda(m=+1) - lambda(m=-1) of this doublet
        # phase budget: splitting with only one bond's phase kept (K and M together)
        budget = {}
        for keep in (('s_a',), ('s_b',), ('cplus', 'cminus'), ('cp',)):
            budget['+'.join(keep)] = float(sector(strip(pK, keep), strip(pM, keep), 1)[i]
                                           - sector(strip(pK, keep), strip(pM, keep), -1)[i])
        ph = lambda p, k: float(np.angle(p[k] * np.sign(p[k].real)))
        row[tag] = dict(E0=float(E0), split=float(split), budget=budget, spreadK=pK['spread'],
                        phases_K={k: ph(pK, k) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')},
                        phases_M={k: ph(pM, k) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')},
                        mod_K={k: float(abs(pK[k])) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')},
                        mod_M={k: float(abs(pM[k])) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')},
                        sign_K={k: float(np.sign(pK[k].real)) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')})
    # bare 6x6 blocks (no elimination of the other plane waves): direct harmonic content of each bond
    ph = lambda p, k: float(np.angle(p[k] * np.sign(p[k].real)))
    for nm, X in (('bare_K', K[np.ix_(P, P)]), ('bare_G', G[np.ix_(P, P)]), ('bare_M', M[np.ix_(P, P)])):
        pb = bonds(X, list(range(6)))
        row[nm] = dict(phases={k: ph(pb, k) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')},
                       mod={k: float(abs(pb[k])) for k in ('s_a', 's_b', 'cp', 'cplus', 'cminus')})
    out.append(row)
    if rec['Theta'] > 1e-9:
        u = row['up']; lo = row['low']
        f = lambda d: ' '.join(f'{k}={v / rec["Theta"]:+.3f}' for k, v in d.items())
        print(f"Theta={rec['Theta']:.4f}  split/Theta up {u['split'] / rec['Theta']:+.4f} low {lo['split'] / rec['Theta']:+.4f}"
              f"  (levels {np.round(lev, 5)})", flush=True)
        print('   K phases/Theta  up:', f(u['phases_K']), '\n   M phases/Theta  up:', f(u['phases_M']), flush=True)
        print('   K phases/Theta low:', f(lo['phases_K']), '\n   M phases/Theta low:', f(lo['phases_M']), flush=True)
        print('   budget/Theta up:', f(u['budget']), '| low:', f(lo['budget']), flush=True)
        for nm in ('bare_K', 'bare_G', 'bare_M'):
            print(f'   {nm} phases/Theta:', f(row[nm]['phases']), ' |mod|:', ' '.join(f'{k}={v:.4f}' for k, v in row[nm]['mod'].items()), flush=True)
        print('   eff mod K up:', ' '.join(f'{k}={v:.4f}' for k, v in u['mod_K'].items()), '| M up:', ' '.join(f'{k}={v:.4f}' for k, v in u['mod_M'].items()), flush=True)
(DATA / f'kpoint_phases_chi{chi:g}_N{N}.json').write_text(json.dumps(out, indent=1))
print(f'done in {time.time() - t0:.0f}s')
