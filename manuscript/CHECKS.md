# Manuscript check (stage after W4), 2026-12-23

## 1. Numbers: manuscript against data files

| Quantity in the manuscript | Data file | Match |
|---|---|---|
| Table III, all 5 rows (Theta, H, R/R0, gap, m, v, xi, widths, Q_top) | data/table3_states.csv | yes (0 mismatches at the printed digits) |
| Slope of the doublet splitting 0.0565 (chi=0.5), 0.155 (chi=1) | data/nonlinear_dirac_summary.json (m_upper_per_Theta) | yes (0.05646, 0.15494) |
| Leading-order law at the measured amplitude 0.0236, 0.0638; ratio 2.4 | same file (single_triplet_OR) | yes (0.02358, 0.06377; 2.39 and 2.43) |
| Effective cubic coefficient 0.53, 0.70; Theta up to 0.67, 0.89; amplitude x2.2, x2.7 | same file | yes |
| Dirac velocity 0.134 -> 0.226; first-order value 0.155 | same file; data/wall_chirality_Th0.39.json | yes |
| mu = 0.0487 against m/Theta0 = 0.0490 | data/leakage_coupling_Th0.39.json | yes |
| Bound segment 0.048 < q_y < 0.084; edge 0.219 + 0.175 q_y | data/leakage_estimate.json | yes |
| Table II phases and splittings; 0.0572; 0.1535 against 0.1551 | data/kpoint_phases_chi*_N18.json, nonlinear_dirac_chi1_N18.csv | yes |
| Berry flux +0.084, -0.050 at Theta = 0.24 | data/nonlinear_chern_chi0.5_N18_H0.00711.npz (radius 0.05) | yes |
| Chern law within 0.003 | data/valley_chern_3wave.csv | yes (max 0.0027); the file has 38 values of Theta, the text said 39: corrected to 38 |
| Q_top 0.189 at kcR = 0.01, scaled viscosity 0.021 | data/viscous_damping.csv | yes |
| 13.4 mm; 5.06-5.48 Hz; 26 mm; 3.3 cm/s; 0.46 Pa; 1e-3 of H_c | data/experiment_numbers.json | yes (13.39; 5.057-5.478; 25.5; 3.33; 0.462; 0.0014) |
| t2/R^2 = -2.13, -5.32, -11.3; 88, 94, 97 beta k_c R; 0.3, 0.9, 2 %; 25 %; denominator 0.076 (Sec. III B, added 2026-12-31) | data/second_order_bond.json | yes |
| Independent solver: 0.056, 0.157 (0.162), levels within 0.8 % / 6 %, 8e-4 (Appendix C) | data/dn_check.json; 0.162 from the stored nmax 4 file of the other repository | yes |
| t/R = 0.089 + 0.756 beta | Eq. (9) evaluated at eps = 0 | yes |
| Hollow depth difference 6 sqrt(3) R sin(Theta/3) (new in W4) | identity checked numerically; solver state Theta = 0.39 gives 0.173 against 0.180 from the first harmonic alone | yes, 4 % from higher harmonics |

Not rechecked here (taken from the W2/W3 records): 0.187 from the wall supercell; the supercell agreement 9e-5; convergence statements of Appendix C.

## 2. References: what each citation supports and how it was checked

All DOIs resolve to the cited record (Crossref, 2026-12-23); none is marked retracted.

| Key | Supports | Read |
|---|---|---|
| lu2017 | valley transport of sound observed; mass set by rotating triangular rods (a mirror is broken, not inversion) | full text, arXiv:1709.05920 |
| ma2016 | valley-Hall photonic structure proposed (theory) | full text, arXiv:1601.06673 |
| laforge2019 | valley-locked gravity-capillary waves observed; hexagonal crystal of rotated triangles | full text, arXiv:1906.00964 |
| makwana2020 | valley-locked water waves in a square structure | full text, arXiv:1912.03232 |
| martin2008 | chiral modes at a wall where the gap changes sign, opposite directions in the two valleys (bilayer graphene, two modes per valley) | full text, arXiv:0709.3522 |
| xiao2007 | Berry curvature of opposite sign in the two valleys when inversion is broken | full text, arXiv:0709.1274 |
| beetz2008 | stripe forcing at the critical wavelength, modulation 5 % of the field; fluids of 4.7 and 120 mPa s | full text, arXiv:0803.3038 |
| boyer2009 | rho = 1324 kg/m^3, surface tension 0.059 N/m, chi_i = 0.69, viscosity close to that of water | full text, arXiv:0909.3504 |
| friedrich2011, shani2010, domino2016, kharbedia2024, cowley1967, gailitis1977, craig1993, zakharov1968 | as cited | full text, earlier (see plan document) |
| semenoff1984 | honeycomb lattice with different atoms on sublattices A and B: energy difference beta gives the mass m = 2 beta/(sqrt(3) alpha a), graphite at beta = 0 | full text (PDF from the author, 2026-12-23) |
| jackiw1976 | Sec. II A: Dirac equation with a mass that tends to +m and -m on the two sides of a kink has one normalizable zero-energy solution, Eq. (2.6), the exponential of the integrated mass | full text (PDF from the author) |
| golubitsky1984 | Eq. (2.11): sum of the three phases Phi, invariant under translations; hexagons at 0 and pi, regular triangles at pi/2, triangles in between (their Fig. 5) | full text (PDF from the author) |
| hoyle2000 | cited beside golubitsky1984 for hexagons and triangles | NOT read in full (record only) |
| lamb | decay rate 2 nu k^2 of a deep-water wave | NOT rechecked (textbook; section number to be added) |

## 3. Figures and tables

- Fonts: all 52 embedded, no Type 3.
- Compile: 12 pages, no undefined or multiply defined labels, no overfull lines, no stuck float.
- Order of first mention: Figs. 1-5 in order; tables were I, III, II -> the early mention of Table III in Sec. VI A removed (it was also inexact: the table stops at Theta = 0.48, below the largest H). Now I, II, III.
- Placement: Fig. 4 on the page of its first mention, Fig. 5 one page after; Table III is on p. 9, with its first mention on p. 6 (Dirac velocity) and its main use on pp. 8-9.
- Unused entries removed from refs.bib: friedrichs2001, echebarria1998, richter2005.
