"""Theta domain wall as a 1D phase-field problem.

The three pattern phases theta_j(s) vary along the wall normal n = (cos phi, sin phi)
(phi measured from G1). Energy per unit wall length (rho g = sigma = k_c = 1):

    E = int ds [ R^2 sum_j c_j^2 (theta_j')^2 - 2 gam R^3 cos(Theta) - H R sum_j cos(theta_j - phi_j(s)) ]
    c_j = G_j_hat . n,  Theta = sum_j theta_j,  phi_j(s) = sgn(s) Theta_h / 3   (template step, pure B).

The gradient term is R^2 L''(k_c)/2 (G_j_hat . grad theta_j)^2 per mode. The three phases contain
Theta (B mode) and the displacement u (E1): theta_j = Theta/3 - G_j.u, so strain relaxation is included.
With u free (no translation pinning), minimizing over u' gives the analytic gradient energy
    f_grad = R^2 cos^2(3 phi) (Theta'/3)^2,
versus (3/2) R^2 (Theta'/3)^2 for a rigid pure-B texture.
"""
import numpy as np
from .model import G

Ghat = G / np.linalg.norm(G, axis=1)[:, None]


def cvec(phi):
    n = np.array([np.cos(phi), np.sin(phi)])
    return Ghat @ n


def grad_stiffness_relaxed(phi):
    """Coefficient of R^2 (Theta'/3)^2 after relaxing u (analytic): cos^2(3 phi)."""
    return np.cos(3 * phi) ** 2


def grad_stiffness_numeric(phi):
    """min over v of sum_j c_j^2 (1 - G_j.v)^2 : numerical check of cos^2(3 phi)."""
    c = cvec(phi)
    a = c ** 2
    M = (a[:, None, None] * G[:, :, None] * G[:, None, :]).sum(0)
    b = (a[:, None] * G).sum(0)
    v = np.linalg.solve(M, b)
    return (a * (1 - G @ v) ** 2).sum()


def phase_wall(R, gam, H, Theta_h, phi, S=400.0, ds=0.25, it=60, tol=1e-13, theta0=None):
    """Newton solution of the Euler-Lagrange equations on s in [-S, S] (Neumann ends).
    Returns dict with s, theta (N,3), Theta, u (N,2), E (energy relative to the two bulk states)."""
    s = np.arange(-S, S + ds / 2, ds)
    N = len(s)
    c2 = cvec(phi) ** 2
    phij = np.sign(s)[:, None] * np.full(3, Theta_h / 3)[None, :]
    if theta0 is None:
        th = phij * 0.5 * (1 + 0 * s[:, None]) * np.tanh(np.abs(s)[:, None] / 5.0)
    else:
        th = theta0.copy()
    # second-difference operator with Neumann ends
    D2 = (np.diag(-2 * np.ones(N)) + np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1))
    D2[0, 0] = D2[-1, -1] = -1
    D2 /= ds ** 2
    for k in range(it):
        Th = th.sum(1)
        # residual r_j = -2 R^2 c_j^2 th_j'' + 2 gam R^3 sin Th + H R sin(th_j - phi_j)
        r = np.stack([-2 * R ** 2 * c2[j] * (D2 @ th[:, j]) + 2 * gam * R ** 3 * np.sin(Th)
                      + H * R * np.sin(th[:, j] - phij[:, j]) for j in range(3)], 1)
        res = np.abs(r).max()
        if res < tol:
            break
        J = np.zeros((3 * N, 3 * N))
        for j in range(3):
            for l in range(3):
                blk = np.diag(2 * gam * R ** 3 * np.cos(Th))
                if j == l:
                    blk = blk - 2 * R ** 2 * c2[j] * D2 + np.diag(H * R * np.cos(th[:, j] - phij[:, j]))
                J[j * N:(j + 1) * N, l * N:(l + 1) * N] = blk
        dx = np.linalg.solve(J, -r.T.ravel())
        th = th + dx.reshape(3, N).T
    Th = th.sum(1)
    # displacement from theta_j = Theta/3 - G_j.u (least squares)
    u = np.linalg.lstsq(G, -(th - Th[:, None] / 3).T, rcond=None)[0].T
    grad = (R ** 2 * c2[None, :] * (np.diff(th, axis=0) / ds) ** 2).sum(1)
    pot = -2 * gam * R ** 3 * np.cos(Th) - H * R * np.cos(th - phij).sum(1)
    pot_bulk = pot[np.abs(s) > 0.8 * S].mean()
    E = (grad.sum() + (pot - pot_bulk).sum()) * ds
    return dict(s=s, theta=th, Theta=Th, u=u, E=E, res=res, iters=k)


def linear_decay_lengths(R, gam, H, Theta_inf, Theta_h, phi):
    """Decay lengths of small deviations from the bulk state (eigenvalues of C^-2 V''/(2R^2)).
    Modes with c_j = 0 have zero length (they follow the template pointwise)."""
    c2 = cvec(phi) ** 2
    d = (Theta_inf - Theta_h) / 3
    V = 2 * gam * R ** 3 * np.cos(Theta_inf) * np.ones((3, 3)) + H * R * np.cos(d) * np.eye(3)
    keep = c2 > 1e-12
    Vk = V[np.ix_(keep, keep)]
    if (~keep).any():   # modes without gradient cost are slaved algebraically: Schur complement
        Vk = Vk - V[np.ix_(keep, ~keep)] @ np.linalg.solve(V[np.ix_(~keep, ~keep)], V[np.ix_(~keep, keep)])
    Cinv = np.diag(1 / np.sqrt(c2[keep]))
    A = Cinv @ Vk @ Cinv / (2 * R ** 2)
    k2 = np.linalg.eigvalsh(A)
    return np.sort(1 / np.sqrt(k2))[::-1]
