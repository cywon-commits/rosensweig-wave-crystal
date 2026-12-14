"""K-valley envelope model of Theta walls (k_cR = 0.01, mu_r = 2, 64 cells).
0-walls (through Theta = 0) for Theta0 = pi/2, pi/6 with w = 10 and natural width 3.5; pi-wall for Theta0 = pi/2.
Projected bulk band edges and decay lengths vs v/m. -> data/envelope_walls.npz, data/envelope_xi.csv"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA, write_csv
from wavecrystal import model as M, envelope as E, supercell as SC

P = M.params(0.0, 2.0)
R = 0.01
t = M.t_an(P) * R
v = abs(M.c_slope(P)) / 2
qys = np.linspace(-0.06, 0.06, 121)
L = 64 * 4 * np.pi
Mx = int(0.5 / (2 * np.pi / L))
out = {}
xi_rows = []
cases = [('zero_pi2_w10', np.pi / 2, 10.0, SC.wall_profile), ('zero_pi6_w10', np.pi / 6, 10.0, SC.wall_profile),
         ('zero_pi2_w3.5', np.pi / 2, 3.5, SC.wall_profile), ('piwall_pi2_w10', np.pi / 2, 10.0, SC.pi_wall_profile)]
for name, Th0, w, prof in cases:
    Eo = E.Envelope(L, Mx, t, P)
    Eo.set_theta(prof(L, Th0, w))
    rows = []
    for qy in qys:
        e, vv = Eo.solve(qy)
        x, pr = Eo.profile(vv, 512)
        wA, wB = SC.wall_weights(x, pr, L)
        rows += [(qy, a, b, c) for a, b, c in zip(e, wA, wB)]
    out[name] = np.array(rows)
    out['bulk_' + name] = E.bulk_edges(t, Th0, qys, P)
    if name.startswith('zero'):
        e, vv = Eo.solve(0.0)
        be = out['bulk_' + name]
        lo, hi = be[60, 5], be[60, 3]
        x, pr = Eo.profile(vv, 4096)
        wA, wB = SC.wall_weights(x, pr, L)
        cand = np.where((e > lo) & (e < hi) & (wB > 0.6))[0]
        j = cand[np.argmin(np.abs(e[cand] - (lo + hi) / 2))]
        xi = SC.decay_length(x, pr[:, j], 3 * L / 4, L)
        m = M.s3 * t * np.sin(Th0 / 3)
        xi_rows.append((name, Th0, w, xi, v / m))
        print(f'{name}: xi={xi:.1f}  v/m={v / m:.1f}')
np.savez_compressed(DATA / 'envelope_walls.npz', qys=qys, **out)
write_csv(DATA / 'envelope_xi.csv', ['case', 'Theta0', 'w', 'xi_fit', 'v_over_m'], xi_rows)
