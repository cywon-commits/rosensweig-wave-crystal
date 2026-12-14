"""Valley Chern numbers of the three K-point bands.

Berry curvature summed over plaquettes of a polar grid on a disk around K
(Fukui-Hatsugai-Suzuki). Bands are the three states with the largest weight on the
K-triplet plane waves (full model) or the 3x3 three-wave Hamiltonian.

Exact result of the three-wave model (-pi < Theta < pi, Theta != 0), K valley:
    C_low = Theta/2pi,  C_mid = sgn(Theta)/2 - Theta/pi,  C_top = -sgn(Theta)/2 + Theta/2pi,
    C_K' = -C_K.
"""
import numpy as np
from .model import G, Kpt, Ktrip, kap, t_an, c_slope, prim_basis, prim_Z, herm_from_GU


def chern_law(Theta):
    s = np.sign(Theta)
    return np.stack([Theta / 2 / np.pi, s / 2 - Theta / np.pi, -s / 2 + Theta / 2 / np.pi], -1)


def _zh(dk, Theta):
    out = 0j
    for Gj in G:
        if np.allclose(dk, Gj):
            out += np.exp(1j * Theta / 3)
        if np.allclose(dk, -Gj):
            out += np.exp(-1j * Theta / 3)
    return out


def H3(q, R, Theta, P):
    """Three-wave Hamiltonian (omega^2 measured from omega_0^2(kappa))."""
    t = t_an(P) * R
    c = c_slope(P)
    H = np.zeros((3, 3), complex)
    for a in range(3):
        H[a, a] = c * (Ktrip[a] / kap) @ q
        for b in range(3):
            if a != b:
                H[a, b] = -t * _zh(Ktrip[a] - Ktrip[b], Theta)
    return H


_I0, _ = prim_basis(Kpt)
_trip_idx = [np.where((_I0 == np.array(i)).all(1))[0][0] for i in [(0, 0), (-1, 0), (-1, -1)]]


def trip_states(q, R, Theta, P, model='3'):
    if model == '3':
        return np.linalg.eigh(H3(q, R, Theta, P))
    kv = Kpt + q + _I0[:, 0:1] * G[0] + _I0[:, 1:2] * G[1]
    H, _, _ = herm_from_GU(kv, prim_Z(_I0, R, Theta), P)
    w, v = np.linalg.eigh(H)
    wt = (np.abs(v[_trip_idx, :]) ** 2).sum(0)
    sel = np.sort(np.argsort(wt)[-3:])
    return w[sel], v[:, sel]


def chern_disk(R, Theta, P, model='3', rmax=None, nr=40, nphi=72):
    """Cumulative Chern numbers C(r) of (low, mid, top) for disks r <= rmax around K."""
    if rmax is None:
        rmax = 40 * t_an(P) * R / (abs(c_slope(P)) / 2)
    rs = np.linspace(0, rmax, nr + 1)
    ph = np.linspace(0, 2 * np.pi, nphi + 1)[:-1]
    V = np.empty((nr + 1, nphi), object)
    v00 = trip_states(np.zeros(2), R, Theta, P, model)[1]
    for i, r in enumerate(rs):
        for j, p in enumerate(ph):
            V[i, j] = v00 if i == 0 else trip_states(r * np.array([np.cos(p), np.sin(p)]), R, Theta, P, model)[1]
    Cr = np.zeros((nr + 1, 3))
    for i in range(nr):
        ring = np.zeros(3)
        for j in range(nphi):
            jj = (j + 1) % nphi
            a, b, c_, d = V[i, j], V[i + 1, j], V[i + 1, jj], V[i, jj]
            for n in range(3):
                ring[n] += np.angle(np.vdot(a[:, n], b[:, n]) * np.vdot(b[:, n], c_[:, n])
                                    * np.vdot(c_[:, n], d[:, n]) * np.vdot(d[:, n], a[:, n]))
        Cr[i + 1] = Cr[i] + ring / (2 * np.pi)
    return rs, Cr
