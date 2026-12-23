"""Coupling ratio r of the leakage estimate (script 17) from bulk matrix elements; no wall supercell.

The Bloch operator in Hermitian form, A(k; Theta) = G^1/2 K G^1/2 on the k-independent grid basis, is built for the
+Theta and the -Theta equilibrium (template phase +pi/2 and -pi/2). H0 = (A+ + A-)/2, H1 = (A+ - A-)/(2 Theta).
At K: the Dirac doublet of H0; H1 in the doublet must be mu sigma_z (mu = m/Theta) and dH0/dk_y must be
v sigma_y + tilt; the wall-mode spinors chi_+- are the eigenvectors of the projected dH0/dk_y.
Coupling to the upper Dirac band at k* = (kx*, K_y): the cell-periodic product p(x) = conj(u_c) (H1 u_chi), with H1
taken at K or at k* (the two orderings of the envelope approximation), has harmonics p_n exp(i n b x); p_0 / mu is the
ratio r of script 17 and n != 0 are the umklapp channels. The width of the wall mode is
gamma = 2 Theta^2 |sum_n p_n T(dk + n b)|^2 / |d lam_c / d k_x| (two final states +-k*, equal by M_x), T the Fourier
transform of (Theta(x)/Theta0) F(x) for a sharp wall and for a tanh wall of width xi = v/m.
Usage: python 18_leakage_coupling.py CHI N NZ H [KXSTAR ...]  -> data/leakage_coupling_Th<Theta>.json (about 10 min at N = 18)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz, H = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
kxs = [float(x) for x in sys.argv[5:]] or [0.065, 0.091, 0.111]
rld = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2]
kstar = json.loads((rld / 'data' / 'hex_elastic.json').read_text())[str(chi)]['kstar']
A0 = NL.A0 / kstar
Gs = NL.triad(A0)
b = np.linalg.norm(Gs[0])
ex = Gs[0] / b
ey = np.array([-ex[1], ex[0]])
Kp = NL.k_point(A0)
if Kp @ ey < 0:
    ey = -ey
assert abs(Kp @ ex - b / 2) < 1e-9 * b
t0 = time.time()
Hs = [0.0] + [h for h in np.geomspace(1e-4, 0.06, 16) if h < H * 0.999] + [H]


def herm_op(bp, k):
    K = bp.hessian(k)
    G = bp.dtn(k)
    K = 0.5 * (K + K.conj().T)
    G = 0.5 * (G + G.conj().T)
    g, V = np.linalg.eigh(G)
    keep = g > 1e-10 * np.abs(g).max()
    S = (V[:, keep] * np.sqrt(g[keep])) @ V[:, keep].conj().T
    A = S @ K @ S
    return 0.5 * (A + A.conj().T)


bps, Th = {}, {}
for s in (+1, -1):
    cf, tc, br = NL.template_branch(chi, N, Nz, A0, Hs, Theta_h=s * np.pi / 2)
    rec = br[-1]
    assert abs(rec['H'] - H) < 1e-12, 'branch did not reach H'
    bps[s], Th[s] = NL.BlochProblemC3v(cf, rec['h'], A0), rec['Theta']
    print(f'sign {s:+d}: Theta={rec["Theta"]:+.4f} R={rec["R"].mean():.5f} res={rec["residual"]:.1e} {time.time() - t0:.0f}s', flush=True)
Theta = 0.5 * (Th[1] - Th[-1])
assert abs(Th[1] + Th[-1]) < 1e-6


def ops(k):
    Ap, Am = herm_op(bps[1], k), herm_op(bps[-1], k)
    return Ap, Am, 0.5 * (Ap + Am), (Ap - Am) / (2 * Theta)


eps = 0.01 * b
Ap, Am, H0K, H1K = ops(Kp)
lp, lm = np.linalg.eigvalsh(Ap), np.linalg.eigvalsh(Am)
print('K: A+ levels', np.round(lp[:7], 5), '\n   A- levels', np.round(lm[:7], 5), f'{time.time() - t0:.0f}s', flush=True)
l0, Z0 = np.linalg.eigh(H0K)
D = Z0[:, 3:5]
print('K: H0 levels', np.round(l0[:7], 5), ' doublet splitting', l0[4] - l0[3])
s3 = D.conj().T @ H1K @ D
mu = np.linalg.eigvalsh(s3)
dH = (ops(Kp + eps * ey)[2] - ops(Kp - eps * ey)[2]) / (2 * eps)
vy = D.conj().T @ dH @ D
ev, C = np.linalg.eigh(vy)
v, tilt = 0.5 * (ev[1] - ev[0]), 0.5 * (ev[1] + ev[0])
chis = D @ C  # columns: slope tilt - v, tilt + v
# sigma_z and sigma_y must anticommute in the doublet: mass term has no diagonal part in the chi basis
sz_in_chi = C.conj().T @ s3 @ C
print(f'H1 in doublet: eigenvalues {mu[0]:+.5f} {mu[1]:+.5f} (m/Theta from the gap {0.5 * (lp[4] - lp[3]) / Theta:.5f}); '
      f'v={v:.4f} tilt={tilt:+.4f}; |<chi|H1|chi>|/mu = {abs(sz_in_chi[0, 0]) / mu[1]:.3f}, {abs(sz_in_chi[1, 1]) / mu[1]:.3f} '
      f'{time.time() - t0:.0f}s', flush=True)
mu0 = 0.5 * (mu[1] - mu[0])
mu0 = 0.5 * (mu[1] - mu[0])
m = mu0 * Theta
xi = v / m
xy = bps[1].c.xy
# convention test: are grid vectors Bloch values (A periodic in k) or cell-periodic parts (A(k+G) = E^+ A(k) E)?
AG = herm_op(bps[1], Kp + Gs[0])
E = np.exp(1j * xy @ Gs[0])
d_val = np.abs(AG - Ap).max()
d_per = np.abs(AG - (E.conj()[:, None] * Ap * E[None, :])).max()
bloch_values = d_val < d_per
print(f'convention: |A(K+G)-A(K)|={d_val:.2e}, |A(K+G)-E^+A(K)E|={d_per:.2e} -> grid vectors are '
      f'{"Bloch values" if bloch_values else "periodic parts"}', flush=True)


def per(vec, k):
    return vec * np.exp(-1j * xy @ k)[:, None] if bloch_values else vec


def T_sharp(k):
    return -2j * k * xi ** 1.5 / (1 + k ** 2 * xi ** 2)


def T_tanh(k):
    return -1j * np.pi * k * xi ** 2 / np.cosh(0.5 * np.pi * k * xi) / np.sqrt(2 * xi)


ns = np.arange(-(N // 2), N // 2)  # all harmonics the grid resolves along G_1
sel = np.abs(ns) <= 2
n0 = int(np.argmin(np.abs(ns)))
out = dict(chi=chi, N=N, H=H, Theta=Theta, mu=mu0, m=m, mu_gap=0.5 * (lp[4] - lp[3]) / Theta, v=v, tilt=tilt, xi=xi, b=b,
           lamD=0.5 * (l0[3] + l0[4]), levels_plus=lp[:7].tolist(), levels_minus=lm[:7].tolist(), bloch_values=bool(bloch_values),
           n=ns.tolist(), points=[])
pts = []
for kx in kxs:
    k = kx * ex + (Kp @ ey) * ey
    _, _, H0s, H1s = ops(k)
    ls, Zs = np.linalg.eigh(H0s)
    c = Zs[:, 4:5]
    uc, uchi = per(c, k), per(chis, Kp)
    hK, hS = per(H1K @ chis, Kp), per(H1s @ c, k)
    ph = np.exp(-1j * np.outer(ns, xy @ Gs[0]))  # (n, grid)
    pK = np.einsum('ng,g,gs->ns', ph, uc[:, 0].conj(), hK)   # p_n for the two spinors (slope -, slope +)
    pS = np.einsum('ng,g,gs->ns', ph, hS[:, 0].conj(), uchi)
    pts.append((kx, ls[4], pK, pS))
    print(f'kx={kx:.3f}: lam_c={ls[4]:.4f} | |p_n|/mu (n=-2..2) slope-: K-ordering ' + ' '.join(f'{abs(x) / mu0:.3f}' for x in pK[sel, 0])
          + ' ; k*-ordering ' + ' '.join(f'{abs(x) / mu0:.3f}' for x in pS[sel, 0]) + f'  {time.time() - t0:.0f}s', flush=True)
    print('            slope+: K-ordering ' + ' '.join(f'{abs(x) / mu0:.3f}' for x in pK[sel, 1])
          + ' ; k*-ordering ' + ' '.join(f'{abs(x) / mu0:.3f}' for x in pS[sel, 1]), flush=True)
dlam = np.gradient([q[1] for q in pts], [q[0] for q in pts])
for (kx, lc, pK, pS), dl in zip(pts, dlam):
    dk = b / 2 - kx
    rec = dict(kx=kx, lam_c=float(lc), dlam_dkx=float(dl), dk=dk, dk_xi=dk * xi)
    for name, pn in (('K', pK), ('kstar', pS)):
        rec[f'p_over_mu_{name}'] = [[abs(x) / mu0 for x in pn[:, s]] for s in (0, 1)]
        for wall, T in (('sharp', T_sharp), ('tanh', T_tanh)):
            Tn = T(-(dk + ns * b))
            for s, lab in ((0, 'minus'), (1, 'plus')):
                Mall = (pn[:, s] * Tn).sum()
                M0 = pn[n0, s] * Tn[n0]
                M3 = (pn[np.abs(ns) <= 3, s] * Tn[np.abs(ns) <= 3]).sum()
                rec[f'gamma_over_gap_{wall}_{lab}_{name}'] = float(2 * Theta ** 2 * abs(Mall) ** 2 / abs(dl) / (2 * m))
                rec[f'gamma_over_gap_{wall}_{lab}_{name}_n0'] = float(2 * Theta ** 2 * abs(M0) ** 2 / abs(dl) / (2 * m))
                rec[f'gamma_over_gap_{wall}_{lab}_{name}_n3'] = float(2 * Theta ** 2 * abs(M3) ** 2 / abs(dl) / (2 * m))
    out['points'].append(rec)
    print(f'kx={kx:.3f} dk*xi={dk * xi:.2f} dlam/dk={dl:.3f}: gamma/gap sharp (all n | |n|<=3 | n=0): '
          + ' '.join(f'{lab}/{name} {rec[f"gamma_over_gap_sharp_{lab}_{name}"]:.3f}|{rec[f"gamma_over_gap_sharp_{lab}_{name}_n3"]:.3f}|{rec[f"gamma_over_gap_sharp_{lab}_{name}_n0"]:.3f}'
                     for lab in ('minus', 'plus') for name in ('K', 'kstar')))
    print('        tanh: ' + ' '.join(f'{lab}/{name} {rec[f"gamma_over_gap_tanh_{lab}_{name}"]:.2e}' for lab in ('minus', 'plus') for name in ('K', 'kstar')))
(DATA / f'leakage_coupling_Th{Theta:.2f}.json').write_text(json.dumps(out, indent=1))
print(f'm={m:.4f} v={v:.4f} xi={xi:.2f}; done in {time.time() - t0:.0f}s')
