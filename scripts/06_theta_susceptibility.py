"""Theta susceptibility to a template field (amplitude equations, eps = 0.02, beta = 1/3, Theta_h = pi/2)
and the universal Dirac-gap curve f(s) = s^-1/2 sin(Theta(s)/3), s = H/(2 gam R^2).
-> data/theta_susceptibility.csv, data/gap_universal.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import amplitude as A

eps, beta, Th_h = 0.02, 1 / 3, np.pi / 2
gam = 3 * beta * (1 + eps)
gam_, g, h = A.coeffs(eps, beta)
Gs = g + 2 * h
R0 = (gam + np.sqrt(gam ** 2 + 8 * eps * Gs)) / (2 * Gs)
x, ev, _ = A.minimize(lambda y: A.energy(y, eps, beta, 0.0, np.zeros(3)), np.array([R0, R0, R0, 0.01, -0.02, 0.01]))
Rh = x[:3].mean()
phi = np.full(3, Th_h / 3)
rows = []
for H in [1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2]:
    x, ev, gm = A.minimize(lambda y: A.energy(y, eps, beta, H, phi), np.array([Rh, Rh, Rh, 0, 0, 0.]))
    Rf = x[:3].mean()
    Th = x[3:].sum()
    rows.append((H, Th, A.theta_reduced(H, gam, Rf, Th_h), H * Rh * np.sin(Th_h / 3) / (2 * gam * Rh ** 3), Rf, ev.min()))
    print(f'H={H:.0e}: Theta full {Th:.6f}, reduced {rows[-1][2]:.6f}')
write_csv(DATA / 'theta_susceptibility.csv', ['H', 'Theta_full', 'Theta_reduced', 'Theta_linear_II4', 'R', 'min_hessian_eig'], rows)
ss = np.logspace(-3, 3, 601)
f = np.array([A.gap_universal(s, Th_h) for s in ss])
j = np.argmax(f)
print(f's* = {ss[j]:.3f}, f_max = {f[j]:.4f}, Theta(s*) = {A.theta_of_s(ss[j], Th_h):.4f}')
write_csv(DATA / 'gap_universal.csv', ['s', 'f'], list(zip(ss, f)))
