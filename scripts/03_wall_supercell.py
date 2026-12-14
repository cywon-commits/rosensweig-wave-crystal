"""Full O(R) supercell with a +-Theta0 wall pair (Theta0 = pi/2, k_cR = 0.01, w = 10/k_c, mu_r = 2).
(i) k_y scans for N = 24, 32, 40 rectangular cells (size stability at K_y),
(ii) fine scan near the K projection for N = 32 with K-triplet content,
(iii) projected bulk spectrum (uniform Theta0, same supercell),
(iv) wall-B mid-gap mode for N = 40: profile, decay length, height map.
Runtime about 5 min. -> data/wall_supercell.npz"""
import numpy as np
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
from _common import DATA
from wavecrystal import model as M, supercell as SC

P = M.params(0.0, 2.0)
R, Th0, w = 0.01, np.pi / 2, 10.0
KY = 0.5 / M.s3
trip = M.k_triplet(R, Th0, P)
gap_lo, gap_hi = trip[1], trip[2]
out = dict(trip=trip)

kys_c = np.linspace(0.0, M.s3 / 4, 61)
for N in [24, 32, 40]:
    sc = SC.Supercell(N, 1.8)
    sc.set_pattern(R, SC.wall_profile(sc.L, Th0, w))
    rows = []
    for ky in kys_c:
        e, dz, I, kv, _ = sc.solve(ky, P, window=(0.095, 0.115))
        x, pr = sc.profile(dz, I, nx=512)
        wA, wB = SC.wall_weights(x, pr, sc.L)
        rows += [(ky, a, b, c) for a, b, c in zip(e, wA, wB)]
    out[f'coarse_N{N}'] = np.array(rows)
    print('coarse scan done N =', N)

kys = np.linspace(0.23, 0.35, 61)
sc = SC.Supercell(32, 1.8)
sc.set_pattern(R, SC.wall_profile(sc.L, Th0, w))
rows = []
for ky in kys:
    e, dz, I, kv, _ = sc.solve(ky, P, window=(0.100, 0.113))
    kn = np.linalg.norm(kv, axis=1)
    p2 = np.abs(dz) ** 2
    p2 /= p2.sum(0, keepdims=True)
    fk = p2[(kn > 0.42) & (kn < 0.74)].sum(0)
    x, pr = sc.profile(dz, I, nx=1024)
    wA, wB = SC.wall_weights(x, pr, sc.L)
    rows += [(ky, a, b, c, d) for a, b, c, d in zip(e, wA, wB, fk)]
out['fine_N32'] = np.array(rows)

scB = SC.Supercell(32, 1.8)
scB.set_pattern(R, SC.const_profile(Th0))
rows = []
for ky in kys:
    I, kv = scB.basis(ky)
    H, _, _ = M.herm_from_GU(kv, scB.Z(I), P)
    e = np.linalg.eigvalsh(H)
    rows += [(ky, x) for x in e[(e > 0.098) & (e < 0.115)]]
out['bulk_N32'] = np.array(rows)

fine = out['fine_N32']
mid = (gap_lo + gap_hi) / 2
Bst = fine[(fine[:, 3] > 0.6) & (fine[:, 1] > gap_lo) & (fine[:, 1] < gap_hi)]
j = np.argmin(np.abs(Bst[:, 1] - mid) + 5 * np.abs(Bst[:, 0] - KY))
kyB, eB = Bst[j, 0], Bst[j, 1]
sc = SC.Supercell(40, 1.8)
sc.set_pattern(R, SC.wall_profile(sc.L, Th0, w))
e, dz, I, kv, _ = sc.solve(kyB, P, window=(0.100, 0.113))
x, pr = sc.profile(dz, I, nx=4096)
wA, wB = SC.wall_weights(x, pr, sc.L)
jj = np.argmax(wB * (np.abs(e - eB) < 0.0015))
xi = SC.decay_length(x, pr[:, jj], 3 * sc.L / 4, sc.L)
m_num = (gap_hi - gap_lo) / 2
v = abs(M.c_slope(P)) / 2
print(f'wall-B mode: w2={e[jj]:.5f}, xi_fit={xi:.1f}, v/m_num={v / m_num:.1f}')
xs = np.linspace(3 * sc.L / 4 - 70, 3 * sc.L / 4 + 70, 421)
ys = np.linspace(0, 4 * 4 * np.pi / M.s3, 175)
X, Y = np.meshgrid(xs, ys, indexing='ij')
field = np.zeros_like(X, dtype=complex)
for c_, k_ in zip(dz[:, jj], kv):
    field += c_ * np.exp(1j * (k_[0] * X + k_[1] * Y))
field /= np.abs(field).max()
Th = SC.wall_profile(sc.L, Th0, w)(xs)[:, None]
zeta0 = sum(2 * np.cos(Gj[0] * X + Gj[1] * Y + Th / 3) for Gj in M.G)
out.update(mode_x=x, mode_prof=pr[:, jj], mode_xi=xi, mode_w2=e[jj], mode_ky=kyB, m_num=m_num,
           map_x=xs - 3 * sc.L / 4, map_y=ys, map_re=field.real, map_zeta0=zeta0, L40=sc.L)
np.savez_compressed(DATA / 'wall_supercell.npz', **out)
