"""Which Theta wall carries the K-valley mode that moves against the band edge (N1 of manuscript/outline.md).

Frame of scripts 16-18: x along G_1 (wall normal), y along the wall with K = (b/2, +kappa/2). Envelope equation in
the Dirac doublet of H0 at K: [-i Vx d/dx + q_y Vy + mu Theta(x) sigma_z] psi = (lam - lam_D) psi, with
Vx, Vy the projected dH0/dk and sigma_z the projected H1/mu. Zero mode: d psi/dx = Theta(x) mu W psi,
W = -i Vx^-1 sigma_z (Hermitian, eigenvalues +-1/v); it is normalisable on the eigenvector of W whose eigenvalue has
the sign opposite to Theta(+inf). Its slope along the wall is <chi| Vy |chi>.
Real-space label of the wall: for Theta > 0 the deeper of the two hollows of the pattern sum_j cos(G_j.x + Theta/3)
sits at G_j.x = +2 pi/3, i.e. displaced from a peak along +G_j ("hollows point along +G_j").
Usage: python 19_wall_chirality.py CHI N NZ H -> data/wall_chirality_Th<Theta>.json (about 3 min at N = 18)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json
import time

import numpy as np
from _common import DATA
from wavecrystal import nonlinear as NL

chi, N, Nz, H = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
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


bps, Th, hf = {}, {}, {}
for s in (+1, -1):
    cf, tc, br = NL.template_branch(chi, N, Nz, A0, Hs, Theta_h=s * np.pi / 2)
    rec = br[-1]
    bps[s], Th[s], hf[s] = NL.BlochProblemC3v(cf, rec['h'], A0), rec['Theta'], rec['h']
Theta = 0.5 * (Th[1] - Th[-1])
xy = bps[1].c.xy
# real-space check of the label: surface height at the two hollows of the Theta > 0 state
xA = np.linalg.solve(np.array([Gs[0], Gs[1]]), np.array([2 * np.pi / 3, 2 * np.pi / 3]))
A = bps[1].c.A


def height_at(h, x):
    f = np.linalg.solve(A, x) % 1.0
    d = np.linalg.norm(((np.linalg.solve(A, xy.T).T - f + 0.5) % 1.0 - 0.5) @ A.T, axis=1)
    return float(h[np.argmin(d)])


zA, zB, z0 = height_at(hf[1], xA), height_at(hf[1], -xA), height_at(hf[1], np.zeros(2))
print(f'Theta={Theta:+.4f}: height at peak {z0:+.4f}, hollow at +x_A (G_j.x = +2pi/3, x_A.ex = {xA @ ex:+.3f}) {zA:+.4f}, '
      f'hollow at -x_A {zB:+.4f} -> deeper hollow along {"+G_1" if zA < zB else "-G_1"} for Theta > 0', flush=True)


def H01(k):
    Ap, Am = herm_op(bps[1], k), herm_op(bps[-1], k)
    return 0.5 * (Ap + Am), (Ap - Am) / (2 * Theta)


eps = 0.01 * b
H0K, H1K = H01(Kp)
l0, Z0 = np.linalg.eigh(H0K)
D = Z0[:, 3:5]
sz = D.conj().T @ H1K @ D
mu = 0.5 * np.ptp(np.linalg.eigvalsh(sz))
Vx = D.conj().T @ ((H01(Kp + eps * ex)[0] - H01(Kp - eps * ex)[0]) / (2 * eps)) @ D
Vy = D.conj().T @ ((H01(Kp + eps * ey)[0] - H01(Kp - eps * ey)[0]) / (2 * eps)) @ D
tr = lambda M_: M_ - 0.5 * np.trace(M_) * np.eye(2)  # noqa: E731
Vx0, Vy0, sz0 = tr(Vx), tr(Vy), tr(sz)
anti = lambda P, Q: np.abs(P @ Q + Q @ P).max()  # noqa: E731
print(f'mu={mu:.5f}; v_x={0.5 * np.ptp(np.linalg.eigvalsh(Vx0)):.4f} v_y={0.5 * np.ptp(np.linalg.eigvalsh(Vy0)):.4f}; traces '
      f'{np.trace(Vx).real / 2:+.1e} {np.trace(Vy).real / 2:+.1e}; anticommutators Vx,sz {anti(Vx0, sz0):.1e} Vy,sz {anti(Vy0, sz0):.1e} '
      f'Vx,Vy {anti(Vx0, Vy0):.1e}  {time.time() - t0:.0f}s', flush=True)
W = -1j * np.linalg.inv(Vx0) @ sz0 / mu
W = 0.5 * (W + W.conj().T)
w, C = np.linalg.eigh(W)
out = dict(chi=chi, N=N, H=H, Theta=Theta, mu=mu, v=float(0.5 * np.ptp(np.linalg.eigvalsh(Vy0))), deeper_hollow_along_plus_G_for_positive_Theta=bool(zA < zB),
           heights=dict(peak=z0, plus=zA, minus=zB), walls=[])
for sign_right in (+1, -1):  # Theta(+inf) > 0: wall "- to +" along +G_1
    i = int(np.argmin(w * sign_right))  # eigenvalue of W with the sign opposite to Theta(+inf)
    chi_ = C[:, i]
    slope = float((chi_.conj() @ Vy0 @ chi_).real)
    name = 'Theta from - to + along +G_1' if sign_right > 0 else 'Theta from + to - along +G_1'
    hollows = 'away from' if (sign_right > 0) == (zA < zB) else 'towards'
    out['walls'].append(dict(wall=name, W_eigenvalue=float(w[i]), slope_at_K=slope, deeper_hollows_point=hollows + ' the wall'))
    print(f'{name}: W eigenvalue {w[i]:+.3f} (1/v = {1 / out["v"]:.3f}), slope d lam/d q_y at K = {slope:+.4f}; '
          f'deeper hollows on both sides point {hollows} the wall')
(DATA / f'wall_chirality_Th{Theta:.2f}.json').write_text(json.dumps(out, indent=1))
print(f'done in {time.time() - t0:.0f}s')
