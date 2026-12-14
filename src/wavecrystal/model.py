"""O(R) plane-wave model of linear surface waves on a hexagonal Rosensweig pattern.

Deep layer, inviscid Hamiltonian model (Zakharov variables, Craig-Sulem DN expansion),
linear magnetization mu_r. Units: rho = g = sigma = 1, so k_c = 1, omega in sqrt(g k_c).

    omega^2 dzeta = rho^-1 G(zeta0) U''[zeta0] dzeta
    G  = G0 + G1[zeta0],  <k|G1|k'> = (k.k' - |k||k'|) zeta0_hat(k-k')
    U'' = L(k) delta + beta W,  W_kk' = 3 A_m S(-k, k-k', k') zeta0_hat(k-k')
    L(k) = 1 + k^2 - A_m |k|,  A_m = 2(1+eps),  beta = (mu_r-1)/(mu_r+1)

The Hermitian form G^1/2 U'' G^1/2 is diagonalized (same spectrum as G U'').
Pattern: zeta0 = sum_j 2R cos(G_j.x + theta_j), Theta = theta_1+theta_2+theta_3.
"""
import numpy as np

s3 = np.sqrt(3.0)
G = np.array([[1.0, 0.0], [-0.5, s3 / 2], [-0.5, -s3 / 2]])   # first-shell reciprocal vectors, sum = 0
kap = 1 / s3                                                   # |K|
Kpt = np.array([0.5, 0.5 / s3])                                # K point used throughout
Ktrip = np.array([Kpt, Kpt - G[0], Kpt + G[2]])                # K-triplet: K1-K2=G1, K2-K3=G2, K3-K1=G3


def params(eps=0.0, mur=2.0, beta=None):
    """Model parameters. beta overrides mu_r when given."""
    b = (mur - 1) / (mur + 1) if beta is None else beta
    return dict(Am=2 * (1 + eps), beta=b, eps=eps)


def Lk(k, P):
    return 1 + k ** 2 - P['Am'] * k


def w0sq(k, P):
    """Flat-surface dispersion omega_0^2 = k L(k) (deep layer)."""
    return k * Lk(k, P)


def t_an(P):
    """Leading-order K-point coupling per unit R: t = R * t_an(P)."""
    return 1.5 * kap ** 2 * Lk(kap, P) + P['beta'] * P['Am'] * (2 * s3 - 1.5) * kap ** 3


def c_slope(P):
    """c = d omega_0^2/dk at kappa = L(kappa) + kappa L'(kappa). Dirac velocity v = |c|/2."""
    return 1 + 3 * kap ** 2 - 2 * P['Am'] * kap


def S3(k1, k2, k3):
    def pair(a, b):
        return (a * b).sum(-1) + np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1)
    return -(pair(k1, k2) + pair(k1, k3) + pair(k2, k3)) / 3


def herm_from_GU(kv, Z, P):
    """Hermitian G^1/2 U'' G^1/2 for plane waves kv (N,2) and Z[a,b] = zeta0_hat(k_a - k_b).
    Returns (H, G^1/2, min eigenvalue of G)."""
    n = len(kv)
    kn = np.linalg.norm(kv, axis=1)
    Ka = kv[:, None, :]
    Kb = kv[None, :, :]
    G1 = ((Ka * Kb).sum(-1) - kn[:, None] * kn[None, :]) * Z
    W = 3 * P['Am'] * S3(np.broadcast_to(-Ka, (n, n, 2)), Ka - Kb, np.broadcast_to(Kb, (n, n, 2))) * Z
    U = np.diag(Lk(kn, P)) + P['beta'] * W
    Gm = np.diag(kn) + G1
    gw, gv = np.linalg.eigh(Gm)
    Gh = (gv * np.sqrt(np.clip(gw, 0, None))) @ gv.conj().T
    H = Gh @ U @ Gh
    return 0.5 * (H + H.conj().T), Gh, gw.min()


def prim_basis(K, nmax=6, kcut=2.2):
    """Plane waves K + m G1 + n G2 with |k| < kcut. Returns integer labels I and momenta kv."""
    m, n = np.meshgrid(np.arange(-nmax, nmax + 1), np.arange(-nmax, nmax + 1), indexing='ij')
    I = np.stack([m.ravel(), n.ravel()], 1)
    kv = K[None, :] + I[:, 0:1] * G[0] + I[:, 1:2] * G[1]
    keep = np.linalg.norm(kv, axis=1) < kcut
    return I[keep], kv[keep]


def prim_Z(I, R, Theta):
    """zeta0_hat on primitive-cell labels for uniform Theta, theta_j = Theta/3 (pure B)."""
    D = I[:, None, :] - I[None, :, :]
    Z = np.zeros(D.shape[:2], complex)
    for idx in [(1, 0), (0, 1), (-1, -1)]:          # G1, G2, G3 in (G1,G2) labels
        Z[(D[..., 0] == idx[0]) & (D[..., 1] == idx[1])] += R * np.exp(1j * Theta / 3)
        Z[(D[..., 0] == -idx[0]) & (D[..., 1] == -idx[1])] += R * np.exp(-1j * Theta / 3)
    return Z


def bulk_H(kpt, R, Theta, P, I=None):
    """Bulk Hermitian matrix at Bloch momentum kpt; I fixes the G labels (default anchored at K)."""
    if I is None:
        I, _ = prim_basis(Kpt)
    kv = kpt[None, :] + I[:, 0:1] * G[0] + I[:, 1:2] * G[1]
    H, _, _ = herm_from_GU(kv, prim_Z(I, R, Theta), P)
    return H


def k_triplet(R, Theta, P):
    """Three eigenvalues of the K-triplet at K (sorted)."""
    w = np.linalg.eigvalsh(bulk_H(Kpt, R, Theta, P))
    w0 = kap * Lk(kap, P)
    return np.sort(w[np.argsort(np.abs(w - w0))[:3]])


def gaps_analytic(R, Theta, P):
    """Band-ordered K-point gaps at leading order: (upper, lower)."""
    t = t_an(P) * R
    return 2 * s3 * t * np.sin(Theta / 3), 2 * s3 * t * np.sin((np.pi - Theta) / 3)
