"""Nonlinear Theta != 0 equilibria of the hexagonal Rosensweig crystal and their K-point bands.

Uses the Paper I solver (package `rosensweig_ld`, branch static-solver-elasticity @ 7da4186):
`hexcell.HexCell` (symmetry-reduced spectral collocation of the full nonlinear magnetostatic
free-surface problem, deep linear ferrofluid, M = M_c by default) and `hexbloch.BlochProblem`
(exact linearization, omega^2 dh = G_q K_q dh). Units l_c = 1, sigma = 1, rho g = 1.

A pure-B template pressure  p_h = H sum_j cos(G_j.x + Theta_h/3)  (G1 + G2 + G3 = 0) is added to the
magnetic pressure in the shape equation. It breaks C6v -> C3v (C3 + the three mirrors containing G_j),
so the cell is reduced with C3v instead of D6. BlochProblem's base magnetostatic solve assumes a
D6-invariant background; `BlochProblemC3v` redoes it in the C3v sector.
"""
import os
import sys

import numpy as np

try:
    import rosensweig_ld  # noqa: F401
except ImportError:      # fall back to a local checkout given by RLD_SRC
    sys.path.insert(0, os.environ.get('RLD_SRC', ''))
from rosensweig_ld.hexcell import HexCell, close_group, D6_GEN          # noqa: E402
from rosensweig_ld.hexbloch import BlochProblem, Sector, full_cell, _solve  # noqa: E402

A0 = 4 * np.pi / np.sqrt(3) * np.array([[1.0, 0.5], [0.0, np.sqrt(3) / 2]])


def triad(A):
    """First-shell reciprocal triad G1 = b1, G2 = b2, G3 = -(b1+b2) (sum zero) of lattice matrix A."""
    Bv = 2 * np.pi * np.linalg.inv(np.asarray(A, float)).T
    b1, b2 = Bv[:, 0], Bv[:, 1]
    assert abs(np.linalg.norm(b1 + b2) - np.linalg.norm(b1)) < 1e-9
    return np.array([b1, b2, -(b1 + b2)])


def c3v_group(A, N):
    """D6 elements (lattice coordinates) that leave a pure-B triad star invariant on the N x N grid."""
    Gs = triad(A)
    I, J = np.meshgrid(np.arange(N), np.arange(N), indexing='ij')
    pts = np.stack([I.ravel(), J.ravel()], 1)
    xy = (np.asarray(A, float) @ (pts / N).T).T
    f = np.cos(xy @ Gs.T + 0.37).sum(1)
    keep = []
    for g in close_group(D6_GEN):
        img = (pts @ g.T) % N
        if np.allclose(f[img[:, 0] * N + img[:, 1]], f, atol=1e-10):
            keep.append(g)
    assert len(keep) == 6, len(keep)
    return keep


class TemplateCell(HexCell):
    """HexCell reduced by C3v with a template pressure H sum_j cos(G_j.x + Theta_h/3)."""

    def __init__(self, chi, N, Nz, A, H=0.0, Theta_h=np.pi / 2):
        super().__init__(chi, N=N, Nz=Nz, A=A, ops=c3v_group(A, N))
        self.Gs = triad(A)
        self.set_template(H, Theta_h)

    def set_template(self, H, Theta_h):
        self.Ht, self.Theta_h = H, Theta_h
        self.ph = H * np.cos(self.xy @ self.Gs.T + Theta_h / 3).sum(1)

    def T(self, h, H1=None):
        h = self.filt(h)
        return self.filt(self.shape(self.pressure(h, H1) + self.ph, h))


def first_shell(cell_full, hf, Gs):
    """Complex first-shell amplitudes R_j e^{i theta_j} = <h e^{-i G_j.x}> on the full grid."""
    return np.array([cell_full.w @ (hf * np.exp(-1j * (cell_full.xy @ G))) for G in Gs])


def d6_equilibrium(chi, N, Nz, A, amp=0.3):
    red = HexCell(chi, N=N, Nz=Nz, A=A, ops='D6')
    Gs = triad(A)
    h, it, ok = red.anderson(amp * red.star([Gs[0], Gs[1], -Gs[2]]), tol=1e-11)
    assert ok, 'D6 equilibrium not converged'
    return red, h


def template_branch(chi, N, Nz, A, Hs, Theta_h=np.pi / 2, tol=1e-11, verbose=False):
    """Continuation in template strength. Returns list of dicts (H, h_full, R_j, theta_j, Theta, residual)."""
    red, h6 = d6_equilibrium(chi, N, Nz, A)
    cf = full_cell(chi, N, Nz, A)
    hf = h6[red.orb]
    tc = TemplateCell(chi, N, Nz, A, 0.0, Theta_h)
    h = hf[tc.rep_idx]
    out = []
    for H in Hs:
        tc.set_template(H, Theta_h)
        h, it, ok = tc.anderson(h, tol=tol, maxit=400)
        if not ok:
            if verbose:
                print('not converged at H =', H)
            break
        hf = h[tc.orb]
        amps = first_shell(cf, hf, tc.Gs)
        res = float(np.abs(tc.T(h) - h).max())
        rec = dict(H=H, h=hf.copy(), R=np.abs(amps), theta=np.angle(amps), Theta=float(np.angle(np.prod(amps))),
                   residual=res, iters=it, tip=float(hf.max()))
        out.append(rec)
        if verbose:
            print(f'H={H:.3e} Theta={rec["Theta"]:.4f} R={rec["R"].mean():.4f} res={res:.1e} it={it}')
    return cf, tc, out


class BlochProblemC3v(BlochProblem):
    """BlochProblem whose base magnetostatic solve uses the C3v sector (valid for Theta != 0)."""

    def __init__(self, cell, h0, A, H1=None):
        self._grp = c3v_group(A, cell.N)
        super().__init__(cell, h0, H1)

    def _base_solve(self):
        c = self.c
        Nz = c.Nz
        S0 = Sector(c, np.zeros(2), [(g, np.zeros(2)) for g in self._grp], [1] * len(self._grp))
        n0 = S0.no * Nz
        A = self.assemble(S0)
        rhs = np.zeros(2 * n0 + 1)
        rhs[np.arange(S0.no) * Nz + Nz - 1] = -self.M * self.h[S0.idx]
        sol = _solve(A, rhs)
        self.pf = S0.E @ sol[:n0].reshape(S0.no, Nz)
        self.pa = S0.E @ sol[n0:2 * n0].reshape(S0.no, Nz)
        Dz, H = c.Dz, c.H
        top = Nz - 1
        Sxf, Syf, _, _ = self.coef['f']
        wf = self.geo['f'][4]
        dzf = self.pf @ Dz.T
        self.Hz = self.H1 - dzf[:, top] / wf
        self.Hx = -(H['x'] @ self.pf[:, top] - Sxf[:, top] * dzf[:, top])
        self.Hy = -(H['y'] @ self.pf[:, top] - Syf[:, top] * dzf[:, top])
        self.Hn = (self.Hz - self.hx * self.Hx - self.hy * self.Hy) / self.s
        self.gx = {lay: (H['x'] @ p) @ Dz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.gy = {lay: (H['y'] @ p) @ Dz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.dz = {'f': dzf, 'a': self.pa @ Dz.T}
        self.dzz = {lay: p @ c.Dzz.T for lay, p in (('f', self.pf), ('a', self.pa))}
        self.hxp = {'f': H['x'] @ self.pf[:, top], 'a': H['x'] @ self.pa[:, 0]}
        self.hyp = {'f': H['y'] @ self.pf[:, top], 'a': H['y'] @ self.pa[:, 0]}


def herm_modes(bp, q):
    """omega^2 and orthonormal grid-basis vectors z (Hermitian form G^1/2 K G^1/2) at Bloch vector q.
    dh = G^1/2 z. The z basis is q-independent, so overlaps give Berry phases."""
    K = bp.hessian(q)
    Gq = bp.dtn(q)
    Ks = 0.5 * (K + K.conj().T)
    Gs_ = 0.5 * (Gq + Gq.conj().T)
    g, V = np.linalg.eigh(Gs_)
    keep = g > 1e-10 * np.abs(g).max()
    S = V[:, keep] * np.sqrt(g[keep])
    Mt = S.conj().T @ Ks @ S
    lam, U = np.linalg.eigh(0.5 * (Mt + Mt.conj().T))
    return lam, V[:, keep] @ U, S @ U


def plane_waves(cell_full, K):
    """Absolute wavevectors K + g of the grid's plane waves (shortest images) and the projector F
    (coefficients c = F^H dh for a periodic part dh on the grid)."""
    N = cell_full.N
    m = np.fft.fftfreq(N) * N
    kv = []
    for m1 in m:
        for m2 in m:
            cand = [cell_full.Bv @ np.array([m1 + k1 * N, m2 + k2 * N]) + K for k1 in (-1, 0, 1) for k2 in (-1, 0, 1)]
            kv.append(min(cand, key=np.linalg.norm))
    kv = np.array(kv)
    F = np.exp(1j * cell_full.xy @ (kv - K).T) / N
    return kv, F


def c3_eigs(cell_full, dh, K):
    """<psi|C3 psi>/<psi|psi> for Bloch modes e^{iK.x} dh(x) at K under the 120-degree rotation about the origin
    (a C3 centre of the template). Eigenmodes give 1, e^{2pi i/3} or e^{-2pi i/3}."""
    kv, F = plane_waves(cell_full, K)
    c = F.conj().T @ dh
    Rm = np.array([[np.cos(2 * np.pi / 3), np.sin(2 * np.pi / 3)], [-np.sin(2 * np.pi / 3), np.cos(2 * np.pi / 3)]])  # R^-1
    rk = kv @ Rm.T
    d = np.linalg.norm(rk[:, None, :] - kv[None, :, :], axis=2)
    dst_all = d.argmin(1)
    ok = d[np.arange(len(kv)), dst_all] < 1e-8 * np.linalg.norm(kv, axis=1).max()
    src, dst = np.arange(len(kv))[ok], dst_all[ok]
    num = (c[src].conj() * c[dst]).sum(0)
    return num / (np.abs(c) ** 2).sum(0)


def k_point(A):
    """K point (2 b1 + b2)/3, |K| = |b|/sqrt3; the same corner as rosensweig_ld scripts/hex_bands.path_points."""
    Gs = triad(A)
    return (2 * Gs[0] + Gs[1]) / 3
