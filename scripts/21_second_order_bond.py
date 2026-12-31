"""Second-order bond of the K-point ring in the first-order plane-wave problem (Sec. III).

At second order in R the bond of the three-site ring is  -(t + t2 e^{-i Theta}) e^{i Theta/3}
(gauge theta_j = Theta/3), t ~ R, t2 ~ R^2.  Levels: lam0' - 2|tau| cos((Theta + 3 arg tau + 2 pi n)/3),
tau = t + t2 e^{-i Theta}.  To first order in t2:
    Delta_up = 2 sqrt3 (t - 2 t2) sin(Theta/3),  Delta_low = 2 sqrt3 (t + 2 t2) sin((pi - Theta)/3),
    singlet-doublet splitting at Theta = 0: 3 (t + t2).

Two extractions of t and t2:
  (levels)        t + t2 from the Theta = 0 splitting, t - 2 t2 from the gap at small Theta;
  (perturbation)  H = H0 + R H1 + R^2 H2 (Hermitian form G^1/2 U'' G^1/2):
                  t2 = -[ H2_{a a'} + sum_q H1_{a q} H1_{q a'} / (lam_a - lam_q) ] e^{+2i Theta/3},
                  split into the triplet of length 2 kappa, all other waves, and the direct term H2.
Output: data/second_order_bond.json
"""
import json
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA
from wavecrystal import model as M

s3 = np.sqrt(3.0)
I0, kv0 = M.prim_basis(M.Kpt)
kn = np.linalg.norm(kv0, axis=1)
A = np.where(abs(kn - M.kap) < 1e-9)[0]
B = np.where(abs(kn - 2 * M.kap) < 1e-9)[0]
assert len(A) == 3 and len(B) == 3


def ts_levels(R, P, dTh=0.01):
    e0 = M.k_triplet(R, 0.0, P)
    split = (e0[1] + e0[2]) / 2 - e0[0]
    e1 = M.k_triplet(R, dTh, P)
    g = (e1[2] - e1[1]) / (2 * s3 * np.sin(dTh / 3))
    return (2 * split / 3 + g) / 3, (split / 3 - g) / 3      # t, t2


def perturbative(P, Th=0.3, h=1e-3):
    """Taylor coefficients of H in R at fixed Theta by central differences."""
    Hp, Hm, H0 = M.bulk_H(M.Kpt, h, Th, P, I0), M.bulk_H(M.Kpt, -h, Th, P, I0), M.bulk_H(M.Kpt, 0.0, Th, P, I0)
    H1 = (Hp - Hm) / (2 * h)
    H2 = (Hp + Hm - 2 * H0) / (2 * h * h)
    lam = np.diag(H0).real
    la = lam[A[0]]
    a, ap = A[0], A[1]
    others = [q for q in range(len(lam)) if q not in A]
    first = H1[a, ap]
    ph1 = first / abs(first)                      # -e^{+-i Theta/3}: phase of the first-order bond
    t = abs(first)
    path = lambda Q: sum(H1[a, q] * H1[q, ap] / (la - lam[q]) for q in Q)
    # second-order bond relative to the first-order one: (t2/t-like) e^{-+i Theta}
    rel = lambda z: z / ph1
    zb, zo, zd = rel(path(B)), rel(path([q for q in others if q not in B])), rel(H2[a, ap])
    tot = zb + zo + zd
    return dict(t=t, zb=zb, zo=zo, zd=zd, tot=tot, dlam=la - lam[B[0]])


def ring_gaps(t, t2, Th):
    tau = t + t2 * np.exp(-1j * Th)
    Phi = Th + 3 * np.angle(tau)
    lv = np.sort([-2 * abs(tau) * np.cos((Phi + 2 * np.pi * n) / 3) for n in range(3)])
    return lv[2] - lv[1], lv[1] - lv[0]


out = dict(eps=0.0, basis=len(kn), by_mu={}, beta_scan=[], gaps=[])
for mu in (1.5, 2.0, 3.0):
    P = M.params(0.0, mu)
    tl, t2l = ts_levels(1e-3, P)
    tl, t2l = tl / 1e-3, t2l / 1e-6
    Th = 0.3
    pr = perturbative(P, Th)
    # relative to the first-order bond the second-order one carries e^{-i Theta} (or its conjugate,
    # depending on the orientation of the pair a, a'): take the orientation with the real result
    ors = min((+1, -1), key=lambda o: abs((pr['tot'] * np.exp(1j * o * Th)).imag))
    sgn = lambda z: (z * np.exp(1j * ors * Th)).real
    rec = dict(beta=P['beta'], t_levels=tl, t_formula=M.t_an(P), t_pert=pr['t'], t2_levels=t2l,
               t2_pert=sgn(pr['tot']), t2_2kappa=sgn(pr['zb']), t2_other=sgn(pr['zo']), t2_direct=sgn(pr['zd']),
               phase_residual=float(abs((pr['tot'] * np.exp(1j * ors * Th)).imag / (pr['tot'] * np.exp(1j * ors * Th)).real)),
               lam_a_minus_lam_b=pr['dlam'], rel_per_R=2 * abs(t2l) / tl, rel_per_beta_R=2 * abs(t2l) / tl / P['beta'])
    out['by_mu'][f'{mu:g}'] = rec
    print(f"mu {mu}: t/R levels {tl:.4f} pert {pr['t']:.4f} formula {M.t_an(P):.4f}; t2/R^2 levels {t2l:.3f} "
          f"pert {rec['t2_pert']:.3f} = 2kappa {rec['t2_2kappa']:.3f} + other {rec['t2_other']:.3f} + direct {rec['t2_direct']:.3f}; "
          f"phase residual {rec['phase_residual']:.1e}; 2|t2|/t = {rec['rel_per_R']:.1f} R = {rec['rel_per_beta_R']:.1f} beta R; dlam {pr['dlam']:.4f}")
    for R in (0.005, 0.01):
        for Th in (0.3, np.pi / 2, 2.5):
            e = M.k_triplet(R, Th, P)
            gu, gl = e[2] - e[1], e[1] - e[0]
            ru, rl = ring_gaps(tl * R, t2l * R * R, Th)
            fu, fl = M.gaps_analytic(R, Th, P)
            lu, ll = 2 * s3 * (tl * R - 2 * t2l * R * R) * np.sin(Th / 3), 2 * s3 * (tl * R + 2 * t2l * R * R) * np.sin((np.pi - Th) / 3)
            out['gaps'].append(dict(mu=mu, R=R, Theta=Th, up=gu, low=gl, up_ring=ru, low_ring=rl, up_lin=lu, low_lin=ll, up_first=fu, low_first=fl))
            print(f"   R {R} Th {Th:.2f}: up/ring {gu / ru:.4f} up/Eq.gaps2 {gu / lu:.4f} up/Eq.gaps {gu / fu:.4f} | "
                  f"low/ring {gl / rl:.4f} low/Eq.gaps2 {gl / ll:.4f} low/Eq.gaps {gl / fl:.4f}")
    e = M.k_triplet(0.005, np.pi, P)
    print(f"   Theta = pi, R 0.005: lower pair splitting {e[1] - e[0]:.2e}")
for b in (0.0, 0.1, 0.2, 1 / 3, 0.5, 0.818):
    P = M.params(0.0, beta=b)
    tl, t2l = ts_levels(1e-3, P)
    tl, t2l = tl / 1e-3, t2l / 1e-6
    out['beta_scan'].append(dict(beta=b, t=tl, t2=t2l, rel_per_R=2 * abs(t2l) / tl))
    print(f"beta {b:.3f}: t/R {tl:.4f} t2/R^2 {t2l:.3f} 2|t2|/t {2 * abs(t2l) / tl:.2f}" + (f" = {2 * abs(t2l) / tl / b:.1f} beta" if b else ''))
json.dump(out, open(DATA / 'second_order_bond.json', 'w'), indent=1, default=float)
print('wrote', DATA / 'second_order_bond.json')
