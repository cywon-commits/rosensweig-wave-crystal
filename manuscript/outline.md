# Paper II: W1 (story) and W2 (figures, section outline)

W1 confirmed by the author on 2026-12-23: key sentence K1, Physical Review E as companion to Paper I, N1 and N4
before W3, N2 and N3 stated as limits. Writing guide: W1-W8, as for Paper I. Units: rho = g = sigma = 1, k_c = 1; beta = (mu_r - 1)/(mu_r + 1); kappa = k_c/sqrt(3) = |K|;
frequencies as omega^2. Sources of every number: README sections and `data/` files named in the last column.

## W1. Key sentence (confirmed 2026-12-23)

K1. We show that the triad phase Theta of a hexagonal Rosensweig pattern is a Dirac mass for the
surface waves that ride on the pattern: a weak magnetic template that sets Theta opens the Dirac point at K by
2 sqrt(3) t sin(Theta/3), and a wall between +Theta and -Theta carries one valley-locked mode per valley. On
nonlinear equilibria we find the mass 2.4 times larger than this leading-order law and the wall mode bound on part
of the gap and elsewhere a resonance whose radiative width is below a tenth of the gap for a step wall and
exponentially smaller for a smooth one, so that its lifetime is set by viscosity unless the wall is sharper than
the pattern wavelength. (Second sentence revised and confirmed by the author on 2026-12-23.)

Sentence 1 is proved at leading order in the amplitude (verb "show"); sentence 2 is numerically checked at
chi = 0.5 (verb "find"), the radiative width within the envelope treatment.

K2 (alternative, application first). A magnetic template turns the spike crystal into a wave guide that can be
redrawn: ... Rejected for now: the projected gap is closed over most of the Dirac gap and the viscous width at
eta = 5 mPa s is as large as the gap (Q_top about 1), so "wave guide" would promise more than the numbers carry.

K3 (alternative, mechanism first). The Dirac mass of a pattern crystal is a weighted sum of winding numbers of the
triad phase: ... Kept as a section (C5), not as the key sentence: verified semi-analytically at chi = 0.5 only.

## W1. Claims, grades, robustness, place

| # | Claim | Grade | Robustness | Place |
|---|---|---|---|---|
| C1 | At K the six pattern waves form two triplets, each A1 + E under C3v; the E doublets are Dirac points at Theta = 0, pi. Theta is the B representation of C6v (odd under C2 and under the mirrors through Gamma-K), so Theta != 0, pi lowers C6v to C3v and is the only pattern variable that can gap them | proved | characters; C3 labels of the nonlinear K modes | Sec. II, Table I, Fig. 1 |
| C2 | O(R) plane-wave model: coupling t = (R/rho)[(3/2) kappa^2 L(kappa) + beta A_m (2 sqrt3 - 3/2) kappa^3]; gaps 2 sqrt3 t sin(Theta/3) (upper) and 2 sqrt3 t sin((pi - Theta)/3) (lower); re-degenerate at Theta = pi; kinematic coupling alone as beta -> 0 | proved (leading order) | plane-wave Bloch problem; limits_*.csv, k_gap_check.csv | Sec. III, Fig. 3 |
| C3 | Valley Chern number is linear in Theta with limit (1/2) sign Theta as Theta -> 0; C_K' = -C_K by time reversal | proved (three-wave model); numerically checked | Wilson loops, three-wave and full O(R) models; valley_chern_*.csv | Sec. III |
| C4 | A template pressure H sum cos(G_j.x + Theta_h/3) sets Theta through 2 gamma R^2 sin Theta = H sin((Theta_h - Theta)/3): the susceptibility is the inverse stiffness of the B1 mode, and near onset the same template gives a larger gap (Delta_D proportional to h_B/(beta R^2)) until Theta saturates at s = H/(2 gamma R^2) = 3.3 | proved (amplitude equations); numerically checked | full minimisation of the amplitude equations; nonlinear equilibria: Theta/Theta_reduced = 1.13 (chi = 0.5), 1.43 (chi = 1) | Sec. IV, Fig. 4(a) |
| C5 | Nonlinear Theta != 0 equilibria: upper-doublet splitting per Theta is 0.0565 (chi = 0.5) and 0.155 (chi = 1), 2.4 times the single-triplet O(R) law; the amplitude grows 2.2-2.7 times along the template branch | numerically checked | one solver, N = 18 and 24 agree; nonlinear_dirac_*.csv | Sec. V, Figs. 2, 3 |
| C6 | Why the mass is larger: in the exact reduction to the six K waves every coupling path carries the phase w Theta/3 with the winding w fixed mod 3 by the momentum transfer; the mass is the bond-weighted sum of windings, and the two-triplet mixing adds to the single-triplet term (0.023 + 0.005 + 0.029 at chi = 0.5) | proved (winding rule); numerically checked at chi = 0.5 | exact Schur reduction 0.0572 vs 0.0572; re-phased O(R^2) operators 0.0584-0.0590 vs 0.0586; the R expansion fails at chi = 1 (stated) | Sec. V, Table II |
| C7 | A wall where Theta changes sign carries one mode per valley, of opposite direction on the two kinds of wall; width xi = v/m; the wall mode is an eigenstate of the wall mirror with eigenvalue equal to its chirality; valleys do not mix for a wall normal to G_1 (K and K' project to different k_y) | proved (envelope); numerically checked at O(R) | envelope model and full O(R) supercell, Theta_0 = pi/2, pi/6: xi 52.5 vs 52.3 and 39.9 vs 42.7; wall_*.csv | Sec. VI, Fig. 4 |
| C8 | At real amplitude the Dirac gap is local: on the k_y line of K the upper Dirac band itself returns at k_x = 0 (band edges at k_x = 0, k_c/2 by M_yT). One kind of wall keeps a bound segment (q_y > 0.048 of a half-width 0.084 at Theta = 0.39); elsewhere the mode is a resonance | numerically checked (bulk); derived (wall) | projected bands, chi = 0.5, N = 18, Theta = 0, 0.24, 0.39; no nonlinear wall supercell | Sec. VI, Fig. 5 |
| C9 | Radiative width: gamma = 2 Theta_0^2 |sum_n p_n T(dk + n k_c)|^2 / |d lambda_c/d k_x|; step wall: gamma/gap = 2 r^2 m^2/(dk^2 v sqrt(alpha delta)), Theta^2 at fixed amplitude; five states along the template branch: 0.006, 0.028, 0.049, 0.070, 0.086 at Theta = 0.14-0.48; wall of width w: exp(-pi dk w), below 1e-4 for w = xi | derived; numerically checked (bulk matrix elements) | H_1 from the +Theta and -Theta equilibria reproduces m/Theta to 0.7 %; two operator orderings agree after the umklapp sum; no wall supercell | Sec. VI, Fig. 5, Appendix |
| C10 | Viscous lifetime: Q_top = (half gap)/(2 nu <k^2>) = 1.0-1.9 at eta = 5 mPa s for Theta = 0.4-0.7; decay length over width l_damp/xi = 0.19 at O(R); viscosity removes the non-localised in-gap branch four times faster than the wall mode | formula; numerically checked | O(R): formula 0.189 vs 0.187; nonlinear: script 11; Paper I impedance not re-derived on Theta != 0 states | Sec. VII |
| C11 | The template pins the two Goldstone phonons at Gamma (omega^2 = 0.052 at H = 0.0167) and separates the lower and upper pattern triplets by 0.011 along Gamma-M-K-Gamma | numerically checked | one state, chi = 0.5, N = 18 | Sec. V, Fig. 2 |
| C12 | A tilted field alone can produce Theta: B first appears in E1 x E2, so Theta is proportional to H_n H_t^3 cos 3 phi | symmetry only | coefficient not computed | one sentence in Discussion |
| C13 | One-dimensional ridge crystal: zone-boundary gap g k_c^2 R [1/4 - eps + beta (1 + eps)] | proved (leading order); numerically checked | plane-wave model | Appendix or Sec. III paragraph |

## W1. Results of N1 and N4 (2026-12-23)

N1 (script 19, `data/wall_chirality_Th0.39.json`). In the frame with x along G_1 and K = (k_c/2, +kappa/2), the
wall where Theta goes from - to + along +G_1 has the K mode with slope d omega^2/d q_y = -0.226, against the band
edge (+0.175): this wall has the bound segment. The other wall (+ to -) has slope +0.226 and is a resonance
throughout. Real-space label: for Theta > 0 the deeper hollows of the pattern are displaced from the peaks along
+G_j (heights -0.439 against -0.266 at Theta = 0.39), so the wall with the bound segment is the one whose deeper
hollows point away from the wall on both sides. Checks: projected velocities v_x = v_y = 0.2264, all three
anticommutators below 1e-13. Envelope level; no wall supercell.

N4 (script 20, `data/experiment_numbers.json`), chi = 0.5 results with density and surface tension of the fluid
of Boyer and Falcon (1324 kg/m^3, 0.059 N/m; its susceptibility is 0.69, not 0.5): wavelength 13.4 mm; Dirac gap
5.06-5.48 Hz at Theta = 0.39 and 4.70-4.94 Hz at Theta = 0.24; wall-mode speed 3.3 cm/s; xi = 26 mm (1.9
wavelengths) and 36 mm. Template: 0.46 Pa per Fourier component for Theta = 0.39, against a magnetic pressure of
46 Pa; as a field, about 36 A/m (45 microtesla, 0.14 % of the critical field) per component. This last conversion
is an estimate for a flat surface and linear magnetisation (dH/M_c = H/4), not a result of the solver.
Viscosity: Q_top = 8.7 at 1 mPa s for Theta = 0.39 (16 at Theta = 0.67); Q_top = 10 needs 0.87 mPa s at
Theta = 0.39 and is reached at 1.1-1.6 mPa s for Theta = 0.48-0.67. Scaling: Q_top proportional to
sigma^(3/4) rho^(1/4)/eta. For the fluid assumed in script 11 (1200 kg/m^3, 0.030 N/m) the same Q_top needs 0.5-0.9 mPa s.

Correction found on the way: the Dirac velocity grows with the amplitude (0.134 at Theta = 0, 0.171 at 0.24, 0.226
at 0.39), so xi = v/m is 16.9 and 12.0 (1/k_c) at Theta = 0.24 and 0.39, not 13.2 and 7.0 as in
`nonlinear_dirac_chi0.5_N18.csv`, which uses the Theta = 0 velocity. "xi three to four times shorter than O(R)"
becomes about two times. Q_top is not affected.

## W2. Point raised before W3 (2026-12-23; wording accepted by the author, now in K1)

The last clause of K1, "so that its lifetime is set by viscosity", holds for eta of a few mPa s (Q_top about 1-2)
and for any wall smoothed over a pattern wavelength or more. For a step wall in a fluid of 1 mPa s the two losses
are comparable from Theta = 0.4 on (Table III). Proposed wording of the second sentence: "... and elsewhere a
resonance whose radiative width is below a tenth of the gap for a step wall and exponentially smaller for a smooth
one, so that its lifetime is set by viscosity unless the wall is sharper than the pattern wavelength."
Also: Fig. 4 shows the O(R) walls A and B; their relation to the walls "- to +" and "+ to -" of Fig. 5 is fixed by
the drawing (wall B: + to -), but the O(R) chirality has not been compared with the nonlinear one.

## W1. Open (stated as limits unless the author asks)

- N2. One nonlinear wall supercell point to test the envelope treatment of C8-C9. Large calculation; optional if
  the paper states the envelope assumption.
- N3. C9 at chi = 1 (the mass is 2.7 times larger there, the projected gap has not been computed).
- N5. The template as a field: the solver imposes a pressure; a magnetostatic template (field modulation as a
  boundary condition) would replace the estimate dH/M_c = H/4.

## W1. Not in this paper

Acoustic phonons, elastic constants, viscous crossover of phonons (Paper I); frozen lattices and colloid transport;
nonlinear magnetisation; Theta near pi (lower-gap physics beyond C2); defects and melting; the coefficient of the
tilted-field Theta (C12 is symmetry only); time-dependent templates.

## W1. Reader and journal (confirmed 2026-12-23: option A)

Option A: Physical Review E, Regular Article, companion to Paper I (same notation, cross-references both ways).
Option B: Physical Review Research or Physical Review Fluids, if the paper is to stand alone for the topological
wave community. Recommended: A, because C5-C9 rest on Paper I's solver and viscous impedance.

## W2. Figures

| Figure | What the reader learns | Claim | State |
|---|---|---|---|
| Fig. 1 | Patterns at Theta = 0, pi/2, pi; Brillouin zone; the K triplet | C1 | drawn (fig1_patterns_bz) |
| Fig. 2 | Gamma-M-K-Gamma bands: O(R) model and nonlinear equilibria at Theta = 0 and 0.39; the Dirac point opens; pinned phonons | C2, C5, C11 | drawn (fig2_bands) |
| Fig. 3 | Gaps against Theta: the sin(Theta/3) laws and the nonlinear masses, ratio 2.4 | C2, C5 | drawn (fig3_gap_theta; fig_nonlinear_dirac to merge as a panel) |
| Fig. 4 | Template layout, Theta(H), wall modes and their profile | C4, C7 | drawn (fig4_wall_modes) |
| Fig. 5 | Bands at K_y with the momentum mismatch; wall modes of the two walls on the projected bands, bound segment q_y = 0.048-0.084; radiative width (step wall, wall of width xi) and viscous width against Theta | C8, C9, C10 | drawn (fig5_bound_and_leakage, make_fig5.py) |
| Table I | Symmetry -> consequence (K little group, C2, T, mirrors of the wall) | C1, C7 | drafted (tables.md) |
| Table II | Bond phases and windings of the six-wave reduction; budget of the mass | C6 | drafted (tables.md) |
| Table III | Numbers per state: H, Theta, R, m, v, xi, gamma/gap, Q_top | C5, C9, C10 | drafted (tables.md, make_table3.py) |

## W2. Section outline (one key sentence each)

I. Introduction. Valley physics needs a sublattice mass; in a self-organised pattern the same role is played by one
phase of the pattern, which a field can set.
II. Model and symmetries. Same Hamiltonian surface dynamics as Paper I; the K-point little group and the
representation of Theta (C1, Table I, Fig. 1).
III. Dirac mass at leading order. Three-wave model at K: t, the two sin laws, valley Chern number, limits
(C2, C3, C13).
IV. Setting Theta with a template. Amplitude equations with a linear forcing; susceptibility and saturation (C4).
V. Nonlinear crystal. Template-driven equilibria on Paper I's solver; bands, masses, and the winding rule that
explains their size (C5, C6, C11; Figs. 2, 3; Table II).
VI. Theta walls. Envelope theory and O(R) supercell (C7); projected gap, bound segment, radiative width (C8, C9;
Figs. 4, 5).
VII. Viscous lifetime. Q_top and what limits it (C10).
VIII. Discussion. What to measure: Theta from the triangular asymmetry of the surface, predicted gap from Theta
alone; template requirements; tilted field (C12); range of validity (deep layer, linear magnetisation, envelope
treatment of the wall).
Appendices. A: derivation of the width formula and the umklapp sum. B: exact six-wave reduction. C: numerical
details and convergence (N = 18 against 24).
