"""Domain-wall supercell in the full O(R) plane-wave model.

Rectangular supercell: x-period L = N * 4 pi (N rectangular cells), y-period a_y = 4 pi / sqrt3.
Plane waves k = (m bx + qx, ky + n by), bx = 1/(2N), by = sqrt3/2.
Pattern zeta0 = sum_j 2R cos(G_j.x + Theta(x)/3): pure-B texture with Theta(x) given.
In (m, n) labels G1 = (2N, 0), G2 = (-N, 1), G3 = (-N, -1).
"""
import numpy as np
from .model import s3, herm_from_GU


class Supercell:
    def __init__(s, N, kcut=1.8):
        s.N = N
        s.L = N * 4 * np.pi
        s.bx = 1 / (2 * N)
        s.by = s3 / 2
        s.kcut = kcut

    def basis(s, ky, qx=0.0):
        mmax = int(np.ceil(s.kcut / s.bx)) + 1
        nmax = int(np.ceil(s.kcut / s.by)) + 1
        m, n = np.meshgrid(np.arange(-mmax, mmax + 1), np.arange(-nmax, nmax + 1), indexing='ij')
        kv = np.stack([m.ravel() * s.bx + qx, ky + n.ravel() * s.by], 1)
        keep = np.linalg.norm(kv, axis=1) < s.kcut
        return np.stack([m.ravel(), n.ravel()], 1)[keep], kv[keep]

    def set_pattern(s, R, Theta_of_x, nx=None):
        N = s.N
        nx = nx or int(2 ** np.ceil(np.log2(8 * s.kcut / s.bx + 16 * N)))
        x = np.arange(nx) * s.L / nx
        s.x = x
        s.Theta = Theta_of_x(x)
        fh = np.fft.fft(np.exp(1j * s.Theta / 3)) / nx      # coefficient of exp(i 2 pi p x / L)
        p = np.fft.fftfreq(nx, 1 / nx).astype(int)
        Dm = int(np.ceil(2 * s.kcut / s.bx)) + 2 * N + 4
        s.Dm = Dm
        Zt = np.zeros((2 * Dm + 1, 5), complex)
        for (M, nj) in [(2 * N, 0), (-N, 1), (-N, -1)]:
            dm = M + p
            ok = np.abs(dm) <= Dm
            np.add.at(Zt, (dm[ok] + Dm, nj + 2), R * fh[ok])
            np.add.at(Zt, (-dm[ok] + Dm, -nj + 2), R * np.conj(fh[ok]))
        s.Zt = Zt

    def Z(s, I):
        D = I[:, None, :] - I[None, :, :]
        ok = (np.abs(D[..., 0]) <= s.Dm) & (np.abs(D[..., 1]) <= 2)
        Z = np.zeros(D.shape[:2], complex)
        Z[ok] = s.Zt[D[..., 0][ok] + s.Dm, D[..., 1][ok] + 2]
        return Z

    def solve(s, ky, P, qx=0.0, window=None):
        """Eigenvalues omega^2 and height eigenvectors dzeta = G^1/2 y (columns)."""
        I, kv = s.basis(ky, qx)
        H, Gh, gmin = herm_from_GU(kv, s.Z(I), P)
        w, y = np.linalg.eigh(H)
        if window is not None:
            sel = (w > window[0]) & (w < window[1])
            w, y = w[sel], y[:, sel]
        return w, Gh @ y, I, kv, gmin

    def profile(s, dz, I, nx=1024):
        """y-averaged |dzeta|^2 along x for each column of dz (normalized)."""
        x = np.arange(nx) * s.L / nx
        out = np.zeros((nx, dz.shape[1]))
        mm = I[:, 0]
        for n in np.unique(I[:, 1]):
            sel = I[:, 1] == n
            ph = np.exp(1j * 2 * np.pi * np.outer(x, mm[sel]) / s.L)
            out += np.abs(ph @ dz[sel, :]) ** 2
        return x, out / out.sum(0, keepdims=True)


def wall_profile(L, Theta0, w):
    """Two walls: A at L/4 (-Theta0 -> +Theta0), B at 3L/4 (+Theta0 -> -Theta0), width w."""
    return lambda x: Theta0 * np.tanh((x - L / 4) / w) * np.tanh((3 * L / 4 - x) / w)


def pi_wall_profile(L, Theta0, w):
    """Walls routed through Theta = pi: Theta0 -> 2pi - Theta0 (= -Theta0 up to a translation)."""
    s = wall_profile(L, 1.0, w)
    return lambda x: np.pi + (np.pi - Theta0) * s(x)


def const_profile(Theta0):
    return lambda x: Theta0 * np.ones_like(x)


def wall_weights(x, prof, L, frac=8):
    """Weight of each state within L/frac of wall A (L/4) and wall B (3L/4)."""
    d = L / frac
    wA = prof[np.abs(x - L / 4) < d].sum(0)
    wB = prof[np.abs(x - 3 * L / 4) < d].sum(0)
    return wA, wB


def decay_length(x, pr, xw, L, xmin=5.0, frac=5):
    """xi from |psi|^2 ~ exp(-2|x - xw|/xi), fitted between xmin and L/frac."""
    dx = np.abs(((x - xw + L / 2) % L) - L / 2)
    sel = (dx > xmin) & (dx < L / frac) & (pr > 1e-14)
    p = np.polyfit(dx[sel], np.log(pr[sel]), 1)
    return -2 / p[0]
