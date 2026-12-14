"""Fast regression checks of the analytic results (run: python -m pytest tests)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from wavecrystal import model as M, chern as C, amplitude as A, wall as W  # noqa: E402

P = M.params(0.0, 2.0)


def test_k_gap_matches_note_table():
    e = M.k_triplet(0.002, np.pi / 6, P)
    assert abs((e[2] - e[1]) / M.gaps_analytic(0.002, np.pi / 6, P)[0] - 1.060) < 2e-3


def test_theta_zero_and_pi_degeneracy():
    e0 = M.k_triplet(0.002, 0.0, P)
    ep = M.k_triplet(0.002, np.pi, P)
    assert abs(e0[2] - e0[1]) < 1e-12 and abs(ep[1] - ep[0]) < 1e-12


def test_beta0_relative_gap_is_geometric():
    Pb = M.params(0.05, beta=0.0)
    e = M.k_triplet(0.0005, np.pi / 6, Pb)
    rel = (e[2] - e[1]) / (M.kap * M.Lk(M.kap, Pb))
    assert abs(rel / (3 * 0.0005 * np.sin(np.pi / 18)) - 1) < 1e-3


def test_valley_chern_linear_law():
    v = abs(M.c_slope(P)) / 2
    for Th in [-0.6 * np.pi, 0.3 * np.pi]:
        rs, Cr = C.chern_disk(0.002, Th, P, '3', rmax=60 * M.t_an(P) * 0.002 / v, nr=40, nphi=48)
        assert np.abs(Cr[-1] - C.chern_law(Th)).max() < 0.01


def test_relaxed_gradient_stiffness():
    for d in [0, 15, 25, 30, 47]:
        p = np.radians(d)
        assert abs(W.grad_stiffness_numeric(p) - np.cos(3 * p) ** 2) < 1e-12


def test_theta_reduced_relation_matches_full_minimum():
    eps, beta, Th_h, H = 0.02, 1 / 3, np.pi / 2, 3e-3
    gam = 3 * beta * (1 + eps)
    gam_, g, h = A.coeffs(eps, beta)
    R0 = (gam + np.sqrt(gam ** 2 + 8 * eps * (g + 2 * h))) / (2 * (g + 2 * h))
    x, ev, _ = A.minimize(lambda y: A.energy(y, eps, beta, H, np.full(3, Th_h / 3)), np.array([R0, R0, R0, 0, 0, 0.]))
    assert abs(x[3:].sum() - A.theta_reduced(H, gam, x[:3].mean(), Th_h)) < 1e-7
