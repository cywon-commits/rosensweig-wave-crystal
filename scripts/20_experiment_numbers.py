"""Numbers for the Discussion (N4 of manuscript/outline.md): the chi = 0.5 results in laboratory units.

Units of the calculation: length l_c = sqrt(sigma/(rho g)), time sqrt(l_c/g), pressure sqrt(rho g sigma).
Viscosity enters as nu~ = eta k_c^2/(rho sqrt(g k_c)) = eta g^(1/4) rho^(-1/4) sigma^(-3/4), so Q_top scales as
sigma^(3/4) rho^(1/4)/eta. Template: the solver imposes a pressure H sum_j cos(G_j.x + Theta_h/3). Its translation
into a field modulation is an ESTIMATE for a flat surface and linear magnetisation: a normal field component
dH cos(G.x) applied from outside changes the magnetic surface pressure by [2 mu_r/(mu_r + 1)] mu0 M dH, and
mu0 M_c^2 = 2 sqrt(rho g sigma)(mu_r + 1)/mu_r at the critical field, hence dH/M_c = H/4 per Fourier component.
-> data/experiment_numbers.json"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))  # noqa: E702
import csv
import json

import numpy as np
from _common import DATA

MU0, G = 4e-7 * np.pi, 9.81
FLUIDS = {'script 11 (rho 1200, sigma 0.030)': (1200., 0.030), 'Boyer-Falcon 2009 (rho 1324, sigma 0.059)': (1324., 0.059)}
chi = 0.5
mur = 1 + chi
rows = list(csv.DictReader(open(DATA / 'nonlinear_dirac_chi0.5_N18.csv')))
coup = {f.stem[-4:]: json.loads(f.read_text()) for f in sorted(DATA.glob('leakage_coupling_Th*.json'))}
out = {}
for name, (rho, sig) in FLUIDS.items():
    lc = np.sqrt(sig / (rho * G))
    tc = np.sqrt(lc / G)
    P = np.sqrt(rho * G * sig)
    Mc = np.sqrt(2 * P * (mur + 1) / (mur * MU0))
    nut = lambda eta: eta * G ** 0.25 * rho ** -0.25 * sig ** -0.75  # noqa: E731
    nut11 = 5e-3 * G ** 0.25 * 1200. ** -0.25 * 0.030 ** -0.75      # the value behind Qtop_eta5 of script 11
    rec = dict(l_c_mm=lc * 1e3, wavelength_mm=2 * np.pi * lc * 1e3, time_unit_ms=tc * 1e3, pressure_unit_Pa=P, M_c_kA_per_m=Mc / 1e3,
               nu_tilde_per_mPas=nut(1e-3), states=[])
    print(f'{name}: l_c={lc * 1e3:.2f} mm, wavelength={2 * np.pi * lc * 1e3:.1f} mm, time unit={tc * 1e3:.2f} ms, pressure unit={P:.1f} Pa, '
          f'M_c={Mc / 1e3:.2f} kA/m, nu~ per mPa s={nut(1e-3):.5f}')
    for r in rows:
        Th, H, Q5 = float(r['Theta']), float(r['H']), float(r['Qtop_eta5'])
        if Th < 0.2:
            continue
        key = f'{Th:.2f}'
        st = dict(Theta=Th, H=H, template_pressure_Pa=H * P, dH_A_per_m=H / 4 * Mc, dB_microT=MU0 * H / 4 * Mc * 1e6,
                  dH_over_Hc=H / 4 * chi / mur, Qtop_at_1mPas=Q5 * nut11 / nut(1e-3), eta_mPas_for_Qtop10=Q5 * nut11 / nut(1e-3) / 10)
        if key in coup:
            c = coup[key]
            lo, hi = c['levels_plus'][3], c['levels_plus'][4]
            f = lambda lam: np.sqrt(lam) / tc / (2 * np.pi)  # noqa: E731
            st.update(f_lower_Hz=f(lo), f_upper_Hz=f(hi), gap_Hz=f(hi) - f(lo), xi_mm=c['xi'] * lc * 1e3, xi_wavelengths=c['xi'] / (2 * np.pi),
                      v_group_cm_s=c['v'] / (2 * np.sqrt(c['lamD'])) * lc / tc * 100)
        rec['states'].append(st)
        print(f'  Theta={Th:.2f}: template {H * P:.2f} Pa per component, dH={st["dH_A_per_m"]:.0f} A/m (dB={st["dB_microT"]:.0f} uT, '
              f'dH/H_c={st["dH_over_Hc"] * 100:.2f} %); Q_top(1 mPa s)={st["Qtop_at_1mPas"]:.1f}, Q_top=10 at eta={st["eta_mPas_for_Qtop10"]:.2f} mPa s'
              + (f'; Dirac gap {st["f_lower_Hz"]:.2f}-{st["f_upper_Hz"]:.2f} Hz ({st["gap_Hz"]:.2f} Hz), xi={st["xi_mm"]:.0f} mm '
                 f'({st["xi_wavelengths"]:.1f} wavelengths), wall-mode speed {st["v_group_cm_s"]:.1f} cm/s' if key in coup else ''))
    out[name] = rec
(DATA / 'experiment_numbers.json').write_text(json.dumps(out, indent=1))
