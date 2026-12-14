"""Amplitude equations for the hexagonal pattern with a template field.

Normalization of the derivation note (zeta0 = sum_j 2 R_j cos(G_j.x + theta_j), rho g = k_c = 1):
    F = -2 eps sum R^2 - 2 gam R1 R2 R3 cos Theta + (g/2) sum R^4 + h sum_{i<j} R_i^2 R_j^2
        - H sum_j R_j cos(theta_j - phi_j),          gam = 3 beta (1+eps)
Quartic coefficients from the project's symmetry/elasticity note: g = 8 g_d, h = 8 h_d,
g_d = 5/16 - beta^2, h_d = [12 sqrt3 - 15 + (2 - 37 sqrt3) beta^2]/16.
With equal template phases phi_j = Theta_h/3 the triple phase obeys (independent of g, h)
    2 gam R^2 sin Theta = H sin((Theta_h - Theta)/3)   ->   Theta ~ h_B/(2 gam R^3), h_B = H R sin(Theta_h/3).
"""
import numpy as np

s3 = np.sqrt(3.0)


def coeffs(eps, beta):
    gd = 5 / 16 - beta ** 2
    hd = (12 * s3 - 15 + (2 - 37 * s3) * beta ** 2) / 16
    return 3 * beta * (1 + eps), 8 * gd, 8 * hd


def energy(x, eps, beta, H, phi):
    R = x[:3]
    th = x[3:]
    gam, g, h = coeffs(eps, beta)
    return (-2 * eps * (R ** 2).sum() - 2 * gam * R.prod() * np.cos(th.sum()) + g / 2 * (R ** 4).sum()
            + h * (R[0] ** 2 * R[1] ** 2 + R[1] ** 2 * R[2] ** 2 + R[0] ** 2 * R[2] ** 2)
            - H * (R * np.cos(th - phi)).sum())


def _grad_hess(f, x, d=1e-5):
    n = len(x)
    g = np.zeros(n)
    Hm = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = d
        g[i] = (f(x + e) - f(x - e)) / (2 * d)
        for j in range(i, n):
            e2 = np.zeros(n); e2[j] = d
            Hm[i, j] = Hm[j, i] = (f(x + e + e2) - f(x + e - e2) - f(x - e + e2) + f(x - e - e2)) / (4 * d * d)
    return g, Hm


def minimize(f, x0, it=200):
    """Damped Newton with |eigenvalue| regularization (finds minima)."""
    x = x0.copy()
    for _ in range(it):
        g, Hm = _grad_hess(f, x)
        w, V = np.linalg.eigh(Hm)
        w = np.maximum(np.abs(w), 1e-6)
        x = x + np.clip(-(V @ ((V.T @ g) / w)), -0.05, 0.05)
        if np.abs(g).max() < 1e-11:
            break
    g, Hm = _grad_hess(f, x)
    return x, np.linalg.eigvalsh(Hm), np.abs(g).max()


def theta_reduced(H, gam, R, Theta_h):
    """Solve 2 gam R^2 sin Theta = H sin((Theta_h - Theta)/3) on [0, Theta_h] (Theta_h < pi)."""
    lo, hi = 0.0, Theta_h
    for _ in range(100):
        mid = (lo + hi) / 2
        f = 2 * gam * R ** 2 * np.sin(mid) - H * np.sin((Theta_h - mid) / 3)
        lo, hi = (mid, hi) if f < 0 else (lo, mid)
    return lo


def theta_of_s(s, Theta_h):
    """Theta for template strength s = H/(2 gam R^2)."""
    return theta_reduced(s, 0.5, 1.0, Theta_h)


def gap_universal(s, Theta_h):
    """Dirac gap / [2 sqrt3 tau (H/2gam)^1/2] = s^-1/2 sin(Theta(s)/3)."""
    return s ** -0.5 * np.sin(theta_of_s(s, Theta_h) / 3)
