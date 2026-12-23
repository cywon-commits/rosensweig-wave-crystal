"""Golden-rule estimate of the leakage of the Theta wall mode into the bulk continuum (no new band calculation).

Inputs: the k_y-projected bulk bands of script 16 (chi = 0.5, N = 18). For a wall along y the continuum that enters
the upper Dirac gap is the upper Dirac band itself at k_x = 0, half a k_x period away from K (k_x = b/2).
Model: Dirac doublet with mass m(x) = mu Theta(x) coupled to a parabolic band lam_c = E_e + alpha k_x^2 by
w Theta(x) exp(-i dk x). Width (full, in lam = omega^2) of the wall mode at detuning delta above the band edge:
    gamma = 2 (w Theta0)^2 |T(dk)|^2 / (2 sqrt(alpha delta)),   T(dk) = int tau(x) F(x) exp(-i dk x) dx,
tau = Theta/Theta0, F the normalized envelope. Sharp wall: F = exp(-|x|/xi)/sqrt(xi); tanh wall of width xi:
F = sech(x/xi)/sqrt(2 xi). The coupling is written w = r mu; script 18 computes it (effective r = 0.9 with all umklapp channels).
-> data/leakage_estimate.csv, data/leakage_estimate.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import csv
import json

import numpy as np
from _common import DATA



def dirac_velocity(Th):
    """d omega^2/dq of the Dirac cone at this amplitude, from script 18 (it grows with the amplitude: 0.171 at
    Theta = 0.24, 0.226 at Theta = 0.39; 0.134 is the small-amplitude value of script 11)."""
    f = DATA / f'leakage_coupling_Th{Th:.2f}.json'
    return json.loads(f.read_text())['v'] if f.exists() else 0.134


def T2_numeric(dk, xi, kind):
    x = np.linspace(-60 * xi, 60 * xi, 400001)
    if kind == 'sharp':
        f = np.sign(x) * np.exp(-np.abs(x) / xi) / np.sqrt(xi)
    else:
        f = np.tanh(x / xi) / np.cosh(x / xi) / np.sqrt(2 * xi)
    return abs(np.trapezoid(f * np.exp(-1j * dk * x), x)) ** 2


def T2_sharp(dk, xi):
    return 4 * dk ** 2 * xi ** 3 / (1 + dk ** 2 * xi ** 2) ** 2


def T2_tanh(dk, xi):
    return 0.5 * np.pi ** 2 * dk ** 2 * xi ** 3 / np.cosh(0.5 * np.pi * dk * xi) ** 2


def load(tags):
    qy, lam = [], []
    for t in tags:
        d = np.load(DATA / f'projected_chi0.5_N18_{t}.npz')
        n = int(d['done'])
        qy += list(d['qy'][:n] * float(d['b']))
        lam += list(d['lam'][:n])
        kx, b, Th = d['kx'] * float(d['b']), float(d['b']), float(d['Theta'])
    o = np.argsort(qy)
    return np.array(qy)[o], np.array(lam)[o], kx, b, Th


rows, out = [], {}
for tags in (['Th039_neg', 'Th039_pos'], ['Th024']):
    qy, lam, kx, b, Th = load(tags)
    V_DIRAC = dirac_velocity(Th)
    i0 = int(np.argmin(abs(qy)))
    l3K, l4K = lam[i0, -1, 3], lam[i0, -1, 4]
    m, lamD = 0.5 * (l4K - l3K), 0.5 * (l4K + l3K)
    Ee = lam[i0, 0, 4]
    alpha = np.polyfit(kx[:4] ** 2, lam[i0, :4, 4], 1)[0]
    ve = np.polyfit(qy, lam[:, 0, 4], 1)[0] if len(qy) > 2 else np.nan
    xi = V_DIRAC / m
    rec = dict(Theta=Th, v=V_DIRAC, m=m, lamD=lamD, E_edge=Ee, alpha=alpha, v_edge=ve, xi=xi, mu=m / Th, b=b)
    if np.isfinite(ve):
        rec['q_star'] = (lamD - Ee) / (ve + V_DIRAC)  # wall mode lamD - v q meets the edge E_e + v_e q
        rec['q_gap'] = m / V_DIRAC
    out[f'{Th:.3f}'] = rec
    print(f'Theta={Th:.3f}: m={m:.4f} lamD={lamD:.4f} E_edge={Ee:.4f} alpha={alpha:.2f} v_edge={ve:.3f} xi={xi:.2f} '
          f'mu=m/Theta={m / Th:.4f}' + (f" q*={rec['q_star']:.3f} (gap half-width in q {rec['q_gap']:.3f})" if 'q_star' in rec else ''))
    for frac in (0.25, 0.5, 0.75):  # position of the wall mode in the gap
        lw = l3K + frac * 2 * m
        delta = lw - Ee
        if delta <= 0:
            continue
        ks = np.sqrt(delta / alpha)
        dk = b / 2 - ks
        dos = 1 / (2 * np.sqrt(alpha * delta))
        for kind, f in (('sharp', T2_sharp), ('tanh', T2_tanh)):
            t2 = f(dk, xi)
            chk = T2_numeric(dk, xi, kind)
            g = 2 * m ** 2 * t2 * dos  # r = 1
            om = np.sqrt(lw)
            rows.append(dict(Theta=Th, frac=frac, lam_w=lw, delta=delta, kstar=ks, dk=dk, dk_xi=dk * xi, wall=kind, T2=t2,
                             T2_numeric=chk, gamma_lam=g, gamma_over_gap=g / (2 * m), leak_rate_omega=g / (4 * om),
                             half_gap_omega=m / (2 * om)))
            print(f'   frac={frac:.2f} delta={delta:.4f} k*={ks:.3f} dk={dk:.3f} dk*xi={dk * xi:.2f} {kind:5s} |T|^2={t2:.3e} '
                  f'(numeric {chk:.3e}) gamma/gap={g / (2 * m):.3e} r^2  leak rate/half gap (omega)={g / (4 * om) / (m / (2 * om)):.3e} r^2')
with open(DATA / 'leakage_estimate.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
(DATA / 'leakage_estimate.json').write_text(json.dumps(out, indent=1))
# scaling check of the sharp-wall law gamma/gap ~ Theta^2 at fixed delta, alpha, dk (mu, v fixed)
V_DIRAC, mu, dk, alpha, delta = 0.226, 0.049, 0.41, 2.6, 0.02
for Th in (0.1, 0.2, 0.4):
    m = mu * Th
    xi = V_DIRAC / m
    print(f'scaling: Theta={Th}: dk*xi={dk * xi:.1f} sharp gamma/gap={m * T2_sharp(dk, xi) / (2 * np.sqrt(alpha * delta)):.3e} '
          f'tanh {m * T2_tanh(dk, xi) / (2 * np.sqrt(alpha * delta)):.3e}')
