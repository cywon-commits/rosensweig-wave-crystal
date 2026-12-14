"""K-valley three-wave envelope model.

Basis: K_a + (m 2pi/L + qx, qy), a = 1..3, exact flat-surface kinetic term omega_0^2(|k|),
coupling -t f_hat_{m-m'} on the cyclic pairs (1,2), (2,3), (3,1), f = exp(i Theta(x)/3).
Isolates the K valley at leading order in R (t = R t_an).
"""
import numpy as np
from .model import Ktrip, w0sq


class Envelope:
    def __init__(s, L, M, t, P):
        s.L, s.M, s.t, s.P = L, M, t, P
        s.m = np.arange(-M, M + 1)
        s.b = 2 * np.pi / L

    def set_theta(s, Theta_of_x, nx=4096):
        x = np.arange(nx) * s.L / nx
        f = np.exp(1j * Theta_of_x(x) / 3)
        fh = np.fft.fft(f) / nx
        D = s.m[:, None] - s.m[None, :]
        s.C = fh[D % nx]

    def H(s, qy):
        n = len(s.m)
        H = np.zeros((3 * n, 3 * n), complex)
        for a in range(3):
            k = np.stack([Ktrip[a, 0] + s.m * s.b, np.full(n, Ktrip[a, 1] + qy)], 1)
            H[a * n:(a + 1) * n, a * n:(a + 1) * n] = np.diag(w0sq(np.linalg.norm(k, axis=1), s.P))
        for a, b in [(0, 1), (1, 2), (2, 0)]:
            H[a * n:(a + 1) * n, b * n:(b + 1) * n] += -s.t * s.C
            H[b * n:(b + 1) * n, a * n:(a + 1) * n] += -s.t * s.C.conj().T
        return H

    def solve(s, qy):
        return np.linalg.eigh(s.H(qy))

    def profile(s, v, nx=1024):
        x = np.arange(nx) * s.L / nx
        n = len(s.m)
        ph = np.exp(1j * np.outer(x, s.m * s.b))
        out = 0
        for a in range(3):
            out = out + np.abs(ph @ v[a * n:(a + 1) * n, :]) ** 2
        return x, out / out.sum(0, keepdims=True)


def bulk_edges(t, Theta0, qys, P, qx=np.linspace(-0.4, 0.4, 1601)):
    """Projected bulk bands of the three-wave model: rows (qy, min0, min1, min2, max0, max1, max2)."""
    out = []
    for qy in qys:
        Es = []
        for qxx in qx:
            Hm = np.zeros((3, 3), complex)
            for a in range(3):
                Hm[a, a] = w0sq(np.linalg.norm(Ktrip[a] + [qxx, qy]), P)
            for a, b in [(0, 1), (1, 2), (2, 0)]:
                Hm[a, b] = -t * np.exp(1j * Theta0 / 3)
                Hm[b, a] = np.conj(Hm[a, b])
            Es.append(np.linalg.eigvalsh(Hm))
        Es = np.array(Es)
        out.append([qy, *Es.min(0), *Es.max(0)])
    return np.array(out)
