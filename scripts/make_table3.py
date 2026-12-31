"""Table III of the manuscript: per template-driven state (chi = 0.5, N = 18) the amplitude, Dirac mass, velocity,
wall width, radiative width over the gap at the gap centre for sharp walls and for a tanh wall of width xi, and the
viscous figure of merit. Sources: script 18 (leakage_coupling_Th*.json), script 11 (nonlinear_dirac_*.csv),
script 20 (experiment_numbers.json). -> data/table3_states.csv and a markdown table on stdout."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import csv
import json

import numpy as np
from _common import DATA
from make_fig5 import width_at_midgap

ex = json.loads((DATA / 'experiment_numbers.json').read_text())
bf = [k for k in ex if k.startswith('Boyer')][0]
Q1 = {round(s['Theta'], 2): s['Qtop_at_1mPas'] for s in ex[bf]['states']}
dirac = {round(float(r['Theta']), 2): r for r in csv.DictReader(open(DATA / 'nonlinear_dirac_chi0.5_N18.csv'))}
rows = []
for f in sorted(DATA.glob('leakage_coupling_Th*.json')):
    c = json.loads(f.read_text())
    Th = round(c['Theta'], 2)
    lo, hi = c['levels_plus'][3], c['levels_plus'][4]
    g = lambda k: [width_at_midgap(c, f'gamma_over_gap_{k}_{o}') for o in ('K', 'kstar')]  # noqa: E731
    sm, sp, tm, tp = g('sharp_minus'), g('sharp_plus'), g('tanh_minus'), g('tanh_plus')
    rows.append(dict(Theta=c['Theta'], H=c['H'], R_over_R0=float(dirac[Th]['R_over_R0']) if Th in dirac else np.nan, lam_lower=lo, lam_upper=hi,
                     m=0.5 * (hi - lo), v=c['v'], xi=c['xi'], sharp_bound_wall=float(np.mean(sm)), sharp_bound_wall_spread=float(np.ptp(sm)),
                     sharp_other_wall_lo=float(np.min(sp)), sharp_other_wall_hi=float(np.max(sp)),
                     tanh_lo=float(np.nanmin(tm + tp)), tanh_hi=float(np.nanmax(tm + tp)), Qtop_1mPas=Q1.get(Th, np.nan)))
rows.sort(key=lambda r: r['Theta'])
with open(DATA / 'table3_states.csv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print('| Theta | H | R/R0 | Dirac gap in omega^2 | m | v | xi (1/k_c) | gamma/gap, sharp, wall - to + | sharp, wall + to - | tanh wall of width xi | Q_top at 1 mPa s |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for r in rows:
    print(f"| {r['Theta']:.2f} | {r['H']:.4f} | {r['R_over_R0']:.2f} | {r['lam_lower']:.4f}-{r['lam_upper']:.4f} | {r['m']:.4f} | {r['v']:.3f} | {r['xi']:.1f} | "
          f"{r['sharp_bound_wall']:.3f} | {r['sharp_other_wall_lo']:.3f}-{r['sharp_other_wall_hi']:.3f} | {r['tanh_lo']:.0e}-{r['tanh_hi']:.0e} | {r['Qtop_1mPas']:.1f} |")
