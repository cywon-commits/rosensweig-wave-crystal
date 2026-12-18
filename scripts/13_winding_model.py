"""Winding bookkeeping of the Theta phases: O(R^2) operators of the Theta = 0 crystal, re-phased.

At Theta = 0 the Bloch operators are expanded as in rld scripts/kpoint_theory.py,
    K = K0 + K1[z1] + K2[z1, z1] + K1r[zr] + ...,   G likewise   (z1 = first shell, zr = higher shells).
A Theta != 0 pattern (symmetric gauge, theta_j = Theta/3) multiplies each matrix element <k|X|k'> by the phase of
the harmonics that carry the momentum transfer q = k - k':
    K1:  q = s G_j            -> e^{i s Theta/3}                       (winding w = s = +-1)
    K2:  q = p1 + p2, p in {+-G_j} (the pair is unique) -> e^{i (s1 + s2) Theta/3}
    K1r: q = p (a higher-shell harmonic)   -> e^{i phi_r(p)}, phi_r measured on the nonlinear equilibrium.
So every bond of the two-triplet theory is a sum of paths with windings w = 1, -2 (a-a, a-b first-shell bonds),
2 and the 2G-harmonic phase (b-b), 0 (a_i-b_i): its Theta phase is a weighted mean of w/3, not the single
lowest-order value that the 6.4 formula uses. The re-phased O(R^2) operators are reduced to the six states exactly
(Schur complement) and the doublet splittings compared with the nonlinear ones.
Variants: 'measured' (phi_r from the equilibrium), 'product' (2G harmonic set to 2 theta, product rule),
'K1only' (only the O(R) vertex re-phased: leading-order bookkeeping).
Usage: python 13_winding_model.py CHI N NZ H  -> data/winding_model_chi<CHI>_N<N>.json
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz, H = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
rld = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2]
sys.path.insert(0, str(rld / 'scripts'))
import kpoint_theory as KT  # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, full_operators  # noqa: E402
kstar = json.loads((rld / 'data' / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A = NL.A0 / kstar
Kq = NL.k_point(A)
Gs = NL.triad(A)                     # zeta_hat(G_j) has phase +Theta/3 for these three
t0 = time.time()
cf, tc, br = NL.template_branch(chi, N, Nz, A, [0.0, H])
h0, hH, Th = br[0]['h'], br[1]['h'], br[1]['Theta']
F0, k0 = KT.plane_waves(cf, np.zeros(2))
c0, cH = F0.conj().T @ h0, F0.conj().T @ hH
bnorm = np.linalg.norm(cf.Bv[:, 0])
sh1 = np.abs(np.linalg.norm(k0, axis=1) - bnorm) < 1e-6
z1 = np.real(F0[:, sh1] @ c0[sh1]); zr = h0 - z1
R1 = float(np.abs(c0[sh1]).mean() / N)
F, kv = KT.plane_waves(cf, Kq)
P = list(sum(KT.triplets(kv, bnorm), []))


def KG(hh):
    K, G = full_operators(BlochProblem(cf, hh), Kq)
    return KT.herm(F.conj().T @ KT.herm(K) @ F), KT.herm(F.conj().T @ KT.herm(G) @ F)


s = 0.05
O = {k: KG(f) for k, f in (('0', 0 * h0), ('+1', s * z1), ('-1', -s * z1), ('+r', s * zr), ('-r', -s * zr), ('h', h0))}
K0, G0 = O['0']
X1 = [(O['+1'][i] - O['-1'][i]) / (2 * s) for i in (0, 1)]
X2 = [(O['+1'][i] - 2 * O['0'][i] + O['-1'][i]) / (2 * s ** 2) for i in (0, 1)]
X1r = [(O['+r'][i] - O['-r'][i]) / (2 * s) for i in (0, 1)]
print(f'operators: {time.time() - t0:.0f}s', flush=True)

# windings by momentum transfer
q = kv[:, None, :] - kv[None, :, :]
first = [(+1, g) for g in Gs] + [(-1, -g) for g in Gs]
tol = 1e-6 * bnorm
w1 = np.zeros(q.shape[:2]); w2 = np.zeros(q.shape[:2])
for sg, g in first:
    w1[np.linalg.norm(q - g, axis=2) < tol] = sg
for s1, g1 in first:
    for s2, g2 in first:
        w2[np.linalg.norm(q - g1 - g2, axis=2) < tol] = s1 + s2
# phase of the higher-shell harmonic carried by each transfer, measured on the Theta != 0 equilibrium
phr = np.zeros(q.shape[:2])
ph_harm = np.angle(cH * np.conj(c0))
big = np.abs(c0) > 1e-8 * np.abs(c0).max()
for i in range(len(kv)):
    d = np.linalg.norm(k0[None, :, :] - q[i][:, None, :], axis=2)
    j = d.argmin(1)
    ok = (d[np.arange(len(kv)), j] < tol) & big[j]
    phr[i, ok] = ph_harm[j[ok]]
is2G = np.zeros(q.shape[:2], bool)
for sg, g in first:
    is2G |= np.linalg.norm(q - 2 * g, axis=2) < tol
print('2G harmonic phase / Theta:', float(np.median(phr[is2G] * np.sign(w2[is2G])) / Th),
      ' (product rule 2/3)', flush=True)


def build(variant):
    out = []
    for i in (0, 1):
        X = X1[i] * np.exp(1j * w1 * Th / 3)
        if variant == 'K1only':
            X = X + X2[i] + X1r[i]
        else:
            r = np.where(is2G, np.sign(w2) * 2 * Th / 3, phr) if variant == 'product' else phr
            X = X + X2[i] * np.exp(1j * w2 * Th / 3) + X1r[i] * np.exp(1j * r)
        out.append(KT.herm((K0, G0)[i] + X))
    return out


def splits(K, G):
    M = np.linalg.inv(G)
    lev = np.sort(np.linalg.eigvals(G @ K).real)[:6]
    res = {}
    for tag, E0 in (('low', lev[:3].mean()), ('up', lev[3:6].mean())):
        Ke, Me = KT.reduce6(K, M, P, E0)
        ev = np.sort(np.linalg.eigvals(np.linalg.solve(Me, Ke)).real)
        # doublet = the two closest levels of each group of three
        grp = ev[:3] if tag == 'low' else ev[3:]
        dd = np.abs(np.diff(grp))
        pair = grp[:2] if dd[0] < dd[1] else grp[1:]
        res[tag] = float(abs(pair[1] - pair[0]) / Th)
    return res, lev.tolist()


out = dict(chi=chi, N=N, H=H, Theta=Th, R1=R1)
for v in ('K1only', 'product', 'measured'):
    out[v], lev = splits(*build(v))
    print(f'{v:9s} split/Theta: up {out[v]["up"]:.4f}  low {out[v]["low"]:.4f}', flush=True)
bpH = NL.BlochProblemC3v(cf, hH, A)
Kx = KT.herm(F.conj().T @ KT.herm(bpH.hessian(Kq)) @ F)
Gx = KT.herm(F.conj().T @ KT.herm(bpH.dtn(Kq)) @ F)
out['exact'], _ = splits(Kx, Gx)
print(f'exact     split/Theta: up {out["exact"]["up"]:.4f}  low {out["exact"]["low"]:.4f}')
# the exact Theta = 0 operators re-phased with the same rule beyond O(R^2) are not available; report the O(R^2)
# truncation error at Theta = 0 instead (levels of K0+K1+K2+K1r vs exact)
lev_or2 = np.sort(np.linalg.eigvals((G0 + X1[1] + X2[1] + X1r[1]) @ (K0 + X1[0] + X2[0] + X1r[0])).real)[:6]
lev_ex = np.sort(np.linalg.eigvals(O['h'][1] @ O['h'][0]).real)[:6]
out['levels_OR2_theta0'], out['levels_exact_theta0'] = lev_or2.tolist(), lev_ex.tolist()
print('Theta = 0 levels O(R^2):', np.round(lev_or2, 5), ' exact:', np.round(lev_ex, 5))
(DATA / f'winding_model_chi{chi:g}_N{N}.json').write_text(json.dumps(out, indent=1))
print(f'done in {time.time() - t0:.0f}s')
