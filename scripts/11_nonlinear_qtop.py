"""Analysis of the nonlinear Theta != 0 equilibria (output of 09): Theta(H) against the reduced amplitude relation,
the K-point Dirac masses of both doublets against the two-triplet formula (rld scripts/kpoint_dirac.py) and the
single-triplet O(R) law, the Dirac velocity from the band slopes, and xi = v/Delta and Q_top at the real amplitude.
Also fits the b-b flux coefficient f of the two-triplet formula (f = 2 at leading order, b-b flux f*Theta).
Usage: python 11_nonlinear_qtop.py [N]   (needs rosensweig_ld or RLD_SRC=<path to its src>)
-> data/nonlinear_dirac_summary.json, data/nonlinear_dirac_chi<CHI>_N<N>.csv"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import json

import numpy as np
from _common import DATA, write_csv
from wavecrystal import nonlinear as NL  # noqa: F401  (imports rosensweig_ld)
from wavecrystal import model as M

N = int(sys.argv[1]) if len(sys.argv) > 1 else 18
rld_data = pathlib.Path(sys.modules['rosensweig_ld'].__file__).resolve().parents[2] / 'data'
sys.path.insert(0, str(rld_data.parent / 'scripts'))
import kpoint_dirac as KD  # noqa: E402  (rld scripts/kpoint_dirac.py: two-triplet doublet formula)
# two-triplet K-point parameters from rld scripts/kpoint_theory.py at the same N where they exist
THEORY = {(0.5, 18): 'kpoint_theory_chi0.5.json', (0.5, 24): 'kpoint_theory_chi0.5_N24.json',
          (1.0, 18): 'kpoint_theory_chi1_N24.json', (1.0, 24): 'kpoint_theory_chi1_N24.json'}


def two_triplet(chi, N):
    d = json.loads((rld_data / THEORY[(chi, N)]).read_text())['exact']
    return {w: KD.doublet(d[tag]['K'], d[tag]['M'], w) for w, tag in (('lower', 'lowpair'), ('upper', 'uppair'))}


def nu_tilde(eta, rho=1200., sigma=0.03, g=9.81):
    kc = np.sqrt(rho * g / sigma)
    return eta / rho * kc ** 2 / np.sqrt(g * kc)


def mass_formula(d, f):
    """Two-triplet first-order doublet splitting per Theta with b-b flux f*Theta (f = 2: kpoint_dirac.py)."""
    a, b = d['v']
    num = a * a * d['tau_a'] - f * b * b * d['tau_b'] + 2 * a * b * d['tau_ab']
    # v^T M_E v from the stored weights: mass_per_Theta = (2/sqrt3)|num_2|/vMv
    num2 = a * a * d['tau_a'] - 2 * b * b * d['tau_b'] + 2 * a * b * d['tau_ab']
    vMv = 2 / np.sqrt(3) * abs(num2) / d['mass_per_Theta']
    return 2 / np.sqrt(3) * abs(num) / vMv


summary = {}
for chi in (0.5, 1.0):
    fn = DATA / f'nonlinear_theta_chi{chi:g}_N{N}.npz'
    if not fn.exists():
        continue
    z = np.load(fn)
    r = z['rows']
    H, Th, R, L = r[:, 0], r[:, 1], r[:, 2:5].mean(1), r[:, 7:13]
    R0 = R[0]
    Lam = chi / (2 + chi)
    gam = 3 * Lam
    P = M.params(0.0, 1 + chi)
    # reduced relation with the measured R (Theta_h = pi/2)
    from wavecrystal.amplitude import theta_reduced
    Th_red = np.array([theta_reduced(h, gam, x, np.pi / 2) for h, x in zip(H, R)])
    small = (Th > 0) & (Th < 0.03)
    gam_eff = np.median(H[small] * np.sin((np.pi / 2 - Th[small]) / 3) / (2 * R[small] ** 2 * np.sin(Th[small])))
    # doublet splittings: with C3 labels (09 records them) the doublet members are the n = +1, -1 states of each
    # group of three, and the signed splitting lambda(+1) - lambda(-1) carries the sign of the mass; without labels
    # the levels are taken in order (lower E = L0, L1; upper E = L3, L4), safe only at small Theta
    labelled = r.shape[1] >= 19
    if labelled:
        lab = r[:, 13:19].astype(int)

        def split(i, grp):
            idx = list(grp)
            p = [j for j in idx if lab[i, j] == 1]
            m = [j for j in idx if lab[i, j] == -1]
            return L[i, p[0]] - L[i, m[0]] if len(p) == 1 and len(m) == 1 else np.nan
        sup = np.array([split(i, (3, 4, 5)) for i in range(len(H))])
        slo = np.array([split(i, (0, 1, 2)) for i in range(len(H))])
        up, lo = np.abs(sup), np.abs(slo)
        sign_up, sign_lo = np.nanmedian(np.sign(sup[1:])), np.nanmedian(np.sign(slo[1:]))
    else:
        up, lo = L[:, 4] - L[:, 3], L[:, 1] - L[:, 0]
        sign_up = sign_lo = np.nan
    ok = (Th > 1e-6) & (Th < 0.025) & np.isfinite(up) & np.isfinite(lo)
    mu = np.polyfit(Th[ok], up[ok] / Th[ok], 1)[1]        # Theta -> 0 limit
    ml = np.polyfit(Th[ok], lo[ok] / Th[ok], 1)[1]
    dd = two_triplet(chi, N)
    f_fit = None
    if True:
        fs = np.linspace(0, 3, 30001)
        err = [(mass_formula(dd['lower'], f) - ml) ** 2 / ml ** 2 + (mass_formula(dd['upper'], f) - mu) ** 2 / mu ** 2 for f in fs]
        f_fit = float(fs[int(np.argmin(err))])
    m_OR = 2 / np.sqrt(3) * M.t_an(P) * R0                     # single-triplet O(R), per Theta
    # Dirac velocity (omega^2 per unit q) of the upper doublet from the Theta = 0 slopes, q -> 0 extrapolation
    v2 = np.nan
    if z['slopes'].size:
        s = z['slopes']
        vals = []
        for ang in np.unique(s[:, 1]):
            ss = s[np.isclose(s[:, 1], ang)]
            ss = ss[np.argsort(ss[:, 0])][:2]
            sp = (ss[:, 6] - ss[:, 5]) / ss[:, 0]                # upper pair splitting / q
            vals.append(sp[0] - (sp[1] - sp[0]) * ss[0, 0] / (ss[1, 0] - ss[0, 0]))
        v2 = float(np.mean(vals)) / 2
    v2_OR = abs(M.c_slope(P)) / 2
    w_up = np.sqrt(0.5 * (L[0, 3] + L[0, 4]))
    K = z['K']
    k2 = float(z['k2_KE'][3:5].mean()) if z['k2_KE'].size else np.nan
    rows = []
    for i in [j for j in range(len(H)) if Th[j] > 1e-6]:
        D2 = up[i] / 2                                           # half gap in omega^2
        xi = v2 / D2
        dw = D2 / (2 * w_up)                                     # half gap in omega
        Q = {eta: dw / (2 * nu_tilde(eta) * k2) for eta in (2e-3, 5e-3, 10e-3)}
        D2_OR = np.sqrt(3) * M.t_an(P) * R[i] * np.sin(Th[i] / 3)
        Q_OR = {eta: (D2_OR / (2 * np.sqrt(M.w0sq(M.kap, P)))) / (2 * nu_tilde(eta) * M.kap ** 2) for eta in (2e-3, 5e-3, 10e-3)}
        rows.append((H[i], Th[i], Th_red[i], R[i] / R0, up[i], lo[i], up[i] / Th[i], lo[i] / Th[i],
                     xi, v2_OR / D2_OR, Q[2e-3], Q[5e-3], Q[10e-3], Q_OR[2e-3], Q_OR[5e-3], Q_OR[10e-3]))
    write_csv(DATA / f'nonlinear_dirac_chi{chi:g}_N{N}.csv',
              ['H', 'Theta', 'Theta_reduced_measR', 'R_over_R0', 'split_upper', 'split_lower', 'split_upper_per_Theta',
               'split_lower_per_Theta', 'xi', 'xi_OR', 'Qtop_eta2', 'Qtop_eta5', 'Qtop_eta10', 'QOR_eta2', 'QOR_eta5', 'QOR_eta10'], rows)
    rec = dict(N=N, R0=float(R0), kcR0=float(R0 * z['kstar']), gamma_lead=gam, gamma_eff=float(gam_eff),
               Theta_max=float(Th.max()), R_over_R0_at_Theta_max=float(R[np.argmax(Th)] / R0),
               m_upper_per_Theta=float(mu), m_lower_per_Theta=float(ml),
               formula_upper=dd['upper']['mass_per_Theta'], formula_lower=dd['lower']['mass_per_Theta'],
               single_triplet_OR=float(m_OR), f_fit=f_fit,
               formula_upper_ffit=float(mass_formula(dd['upper'], f_fit)) if f_fit is not None else None,
               formula_lower_ffit=float(mass_formula(dd['lower'], f_fit)) if f_fit is not None else None,
               v2_upper=v2, v2_OR=float(v2_OR), k2KE_over_K2_upper=float(k2 / (K @ K)) if k2 == k2 else None,
               theory_file=THEORY[(chi, N)], omega_upper=float(w_up), labelled=bool(labelled), sign_upper=float(sign_up), sign_lower=float(sign_lo))
    summary[f'{chi:g}_N{N}'] = rec
    print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in rec.items()}))
    for row in rows[::3]:
        print('  H=%.2e Th=%.3f (red %.3f) R/R0=%.2f  m_up/Th=%.4f m_lo/Th=%.4f  xi=%.1f (O(R) %.1f)  Q(5mPa s)=%.2f (O(R) %.2f)'
              % (row[0], row[1], row[2], row[3], row[6], row[7], row[8], row[9], row[11], row[14]))
out = DATA / 'nonlinear_dirac_summary.json'
old = json.loads(out.read_text()) if out.exists() else {}
old.update(summary)
out.write_text(json.dumps(old, indent=1))
