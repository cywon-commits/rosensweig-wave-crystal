"""Independent check of the nonlinear Dirac mass (Sec. VI, Appendix C) with a different solver.

The solver is the spectral Dirichlet-to-Neumann model of the repository rosensweig-lattice-dynamics
(package rosensweig_ld: dn.DNModel, static.HexSolver with a B-type pressure on the first star in place
of the template, bloch.bloch_eigs; script scripts/kpoint_gap.py). It shares no code with the collocation
solver (hexcell) used for the results of this paper. Needs a checkout of that repository at commit
82fbeef or later (branch claude/loving-albattani-fp5hcu at the time of writing).

    python 22_dn_check.py <path to the rosensweig-lattice-dynamics checkout>
        -> data/dn_check.json, data/dn_check_chi0.5.npz, data/dn_check_chi1.npz

Runs (lattice wavenumber k* of this paper's stress-free states, field at eps = 0 within 1e-3,
pressure h = 0.01 and 0.02 R omega_B^2):
    chi = 0.5: kpoint_gap.py 1.5 0 --nmax 6 --kp 0.995220798717222 --hmax 0.02 --steps 2            (~3 min)
    chi = 1:   kpoint_gap.py 2.0 0 --nmax 5 --mapped --kp 0.9574711700978776 --hmax 0.02 --steps 2  (~14 min)
Output: splitting of the upper doublet per unit Theta (between the two forced states and from the origin),
the six pattern levels at K for Theta = 0, and the values of this paper for comparison.
"""
import json
import os
import shutil
import subprocess
import sys
import pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import numpy as np
from _common import DATA

rld = pathlib.Path(sys.argv[1]).resolve()
RUNS = {'0.5': (['1.5', '0', '--nmax', '6', '--kp', '0.995220798717222', '--hmax', '0.02', '--steps', '2'],
                'kpoint_gap_mu1.5_eps-0.000267784_n6_kp0.995221.npz'),
        '1': (['2.0', '0', '--nmax', '5', '--mapped', '--kp', '0.9574711700978776', '--hmax', '0.02', '--steps', '2'],
              'kpoint_gap_mu2_eps-0.000717353_n5_mapped_kp0.957471.npz')}
summ = json.loads((DATA / 'nonlinear_dirac_summary.json').read_text())
out = {'rld_commit': subprocess.check_output(['git', 'rev-parse', '--short', 'HEAD'], cwd=rld, text=True).strip()}
for chi, (args, name) in RUNS.items():
    f = rld / 'data' / name
    if '--rerun' in sys.argv or not f.exists():
        subprocess.run([sys.executable, 'scripts/kpoint_gap.py', *args], cwd=rld, check=True,
                       env=dict(os.environ, PYTHONPATH=str(rld / 'src')))
    shutil.copy(f, DATA / f'dn_check_chi{chi}.npz')
    z = np.load(f, allow_pickle=True)
    col = list(z['columns'])
    t = z['table']
    Th = t[:, col.index('Theta')]
    if 'gap_upper_doublet' in col:
        g = t[:, col.index('gap_upper_doublet')]
        six = t[0, col.index('six_0'):col.index('six_5') + 1]
    else:                                  # older files: the Dirac pair is the upper two of the kappa triplet
        g = t[:, col.index('gap')]
        six = None
    here = json.loads((DATA / f'kpoint_phases_chi{chi}_N18.json').read_text())[0]['levels']
    rec = dict(mu=float(z['mu']), eps=float(z['eps']), kp=float(z['kp']), nmax=int(z['nmax']), dn=str(z['dn']),
               kcR=float(z['R0']) * float(z['kp']), Theta=Th.tolist(), split=g.tolist(),
               slope_between=float((g[2] - g[1]) / (Th[2] - Th[1])), slope_from_origin=float(g[1] / Th[1]),
               split_at_Theta0=float(g[0]), six_levels=None if six is None else six.tolist(),
               this_paper_slope=summ[f'{chi}_N18']['m_upper_per_Theta'], this_paper_six_levels=here,
               this_paper_kcR=summ[f'{chi}_N18']['kcR0'])
    out[chi] = rec
    print(f"chi {chi}: slope {rec['slope_between']:.4f} (from the origin {rec['slope_from_origin']:.4f}; numerical splitting at "
          f"Theta = 0 {rec['split_at_Theta0']:.1e}) | this paper {rec['this_paper_slope']:.4f} | k_c R {rec['kcR']:.4f} "
          f"(this paper {rec['this_paper_kcR']:.4f})")
    if six is not None:
        print('   six levels  ', np.round(six, 5), '\n   this paper  ', np.round(here, 5),
              '\n   rel. diff.  ', np.round(np.array(six) / np.array(here) - 1, 4))
(DATA / 'dn_check.json').write_text(json.dumps(out, indent=1))
print('wrote', DATA / 'dn_check.json')
