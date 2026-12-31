# rosensweig-wave-crystal

Paper II of the Rosensweig-crystal project: the hexagonal ferrofluid spike lattice as a
self-organized crystal for surface waves. The K-point Dirac mass is set by the pattern's
triple phase Θ = θ₁+θ₂+θ₃, and ±Θ domain walls carry valley-locked boundary modes.

Companion: `rosensweig-lattice-dynamics` (Paper I, phonons of the spike lattice).

## Model and conventions

- Deep layer, inviscid Hamiltonian surface waves (Zakharov variables, Craig–Sulem DN expansion),
  linear magnetization μ_r, magnetic Atwood number β = (μ_r−1)/(μ_r+1).
- Units ρ = g = σ = 1, so k_c = 1, frequencies in √(g k_c), lengths in 1/k_c.
- Flat-surface stiffness L(k) = 1 + k² − A_m k, A_m = 2(1+ε); dispersion ω₀² = k L(k).
- Pattern ζ₀ = Σⱼ 2R cos(Gⱼ·x + θⱼ), |Gⱼ| = k_c, ΣGⱼ = 0. Θ = 0 is the up-pointing hexagon.
- O(R) plane-wave model: ω² δζ = G(ζ₀) U''[ζ₀] δζ with G = G₀ + G₁[ζ₀], U'' = L + βW[ζ₀]
  (`src/wavecrystal/model.py`). It reproduces the derivation note's K-point table
  (1.116, 1.060, 1.030, 1.015 at k_cR = 0.004 … 0.0005).

## Results (k_cR = 0.01, μ_r = 2, ε = 0 unless stated)

| Result | Formula / value | Script | Grade |
|---|---|---|---|
| K-point gaps | Δ_up = 2√3 t sin(Θ/3), Δ_low = 2√3 t sin((π−Θ)/3) | 01, 05 | numerically checked |
| Valley Chern numbers (K) | C_low = Θ/2π, C_mid = ½ sgnΘ − Θ/π, C_top = −½ sgnΘ + Θ/2π; C_K' = −C_K | 02 | proof (three-wave model) + numerics |
| Wall modes | one mode per valley per 0-wall, opposite on the two walls, valley-locked | 03, 04 | numerically checked |
| Mode width | ξ = v/m, v = abs(dω₀²/dk at κ)/2, m = half K gap | 03, 04 | numerically checked |
| π-walls | no clean waveguide (lower gap closed in projection) | 04 | envelope model |
| β → 0 | Δ_D/ω₀²(κ) = 3 k_cR sin(Θ/3), field independent | 05 | numerically checked |
| O(R²) gap correction | ≈ 95β k_cR (magnetic vertex) | 05 | numerically checked |
| Θ susceptibility | 2γR² sinΘ = H sin((Θ_h−Θ)/3); Θ ≈ h_B/(2γR³), h_B = HR sin(Θ_h/3) | 06 | reduced relation + numerics |
| Gap optimum vs template | Δ_D peaks at s = H/(2γR²) ≈ 3.3 (Θ_h = π/2) | 06 | on reduced relation |
| Wall gradient stiffness | R² cos²(3φ)(Θ′/3)² with free translations; (3/2)R²(Θ′/3)² pinned | 07 | proof + numerics |
| Template walls | width 1.5–4.5/k_c ≪ ξ (sharp-wall regime) | 07 | numerically checked |
| Viscous damping | Q_top = ℓ_damp/ξ = (half gap in ω)/(2ν⟨k²⟩) ∝ k_cR sin(Θ/3)/ν̃ | 08 | leading order |

### Nonlinear Θ ≠ 0 equilibria (full magnetostatic free-surface solver of Paper I, M = M_c, real amplitude)

χ = 0.5 (k_cR₀ = 0.084) and χ = 1 (k_cR₀ = 0.155); template p_h = H Σⱼ cos(Gⱼ·x + π/6). N = 18, checked at N = 24.

| Result | χ = 0.5 | χ = 1 | Script |
|---|---|---|---|
| Θ/Θ_reduced at small H (γ_eff vs 3β) | 1.13 (0.53 vs 0.60) | 1.43 (0.70 vs 1.00) | 09, 11 |
| Θ reached at the largest H; R/R₀ there | 0.67; 2.2 | 0.89; 2.7 | 09 |
| Upper-doublet (wall-gap) Dirac splitting / Θ, Θ → 0 | 0.0565 (N = 24: 0.0565) | 0.155 (N = 24: 0.155) | 11 |
| Two-triplet formula (Paper I notes 6.4), b–b flux 2Θ | 0.0587 | 0.214 | rld kpoint_dirac |
| Single-triplet O(R) | 0.0236 | 0.0638 | model |
| Lower-doublet splitting / Θ (formula) | 0.0061 (0.0127) | 0.0033 (0.032) | 11 |
| Phase of the 2G harmonic / Θ (product rule 2/3) | 0.39 | 0.15 | — |
| Fitted b–b flux coefficient f (2 at leading order) | 1.59 (fits both doublets) | 1.15 (upper still 0.188) | 11 |
| Dirac velocity dω²/dq of the upper doublet (O(R): 0.155) | 0.134 | 0.090 | 09 |
| ξ = v/m in 1/k_c, O(R) at the same R in brackets | 19 (57) at Θ = 0.18 | 4.6 (18) at Θ = 0.23 | 11 |
| Q_top at η = 5 mPa·s (η = 2 mPa·s: × 2.5), Θ = 0.4–0.7 | 1.0–1.9 | 1.0–1.5 | 11 |
| Berry flux of the upper doublet, Θ = 0.24, \|q−K\| ≤ 0.05 / 0.1 | +0.084, −0.050 / +0.156, −0.099 (massive Dirac ±0.083 / ±0.198) | — | 10 |

The C₃ label of each K level (eigenvalue e^{2πin/3} about the template's C₃ centre) identifies the doublet
members through level crossings; the lower doublet of χ = 1 changes the sign of its mass near Θ ≈ 0.66.

### Where the Θ phases of the two-triplet theory come from (scripts 12, 13)

- Exact Schur reduction of the Θ ≠ 0 operators to the six K plane waves (script 12) reproduces the splittings
  (χ = 0.5: 0.0572 vs 0.0572; χ = 1: 0.1535 vs 0.1551 at the smallest Θ). The antiunitary symmetry σ_v·T keeps
  a_i–b_i bonds real and c₋ = c₊*; what is left are the phases of s_a, s_b, c₊ in K and in M separately.
  Splitting budget (χ = 0.5, upper): s_a 0.023, s_b 0.005, c± 0.029 per Θ; χ = 1: 0.042, 0.043, 0.069.
- K and M bonds carry different phases, and neither equals the lowest-order value (1/3, −2/3, 1/3 per Θ) that the
  6.4 formula uses: χ = 0.5 upper K (0.52, −0.30, 0.47), M (0.27, 0.39, −0.03); χ = 1 upper K (0.83, 0.05, 0.57),
  M (−0.12, −0.84, 0.09).
- Winding rule (script 13): a bond is a sum of paths whose phase is wΘ/3, with w fixed mod 3 by the momentum
  transfer (a–a, a–b first shell: w = 1, −2, …; b–b: 2, −1; a_i–b_i: 0). Re-phasing the O(R²) operators of the
  Θ = 0 crystal by this rule gives the upper splitting 0.0584–0.0590 vs exact 0.0586 (χ = 0.5, Θ = 0.019);
  keeping only the w = 1 vertex gives 0.0425. The O(R²) truncation already misplaces the lower group at Θ = 0
  (χ = 0.5) and diverges at χ = 1 (k_cR = 0.155), so there only the exact reduction applies.

## Reproduce

```bash
pip install -r requirements.txt
cd scripts
python 01_k_gap_check.py        # seconds
python 02_valley_chern.py       # ~1 min
python 03_wall_supercell.py     # ~5 min
python 04_envelope_walls.py     # ~30 s
python 05_limits.py
python 06_theta_susceptibility.py
python 07_wall_profile.py
python 08_viscous_damping.py    # ~30 s
python 21_second_order_bond.py  # seconds; second-order ring bond t2 (paper Sec. III B) -> data/second_order_bond.json
python make_figures.py
cd .. && python -m pytest tests
```

Nonlinear part (Paper I solver, `pip install -r requirements-nonlinear.txt`, or `PYTHONPATH=<rld checkout>/src`):

```bash
cd scripts
python 09_nonlinear_theta.py 0.5 18 12       # ~10-20 min each
python 09_nonlinear_theta.py 1.0 18 12
python 09_nonlinear_theta.py 0.5 24 14 1e-4,2.346e-4,5.506e-4,1.292e-3 noslope   # convergence, ~25 min
python 09_nonlinear_theta.py 1.0 24 14 1e-4,3.022e-4,9.132e-4,2.759e-3 noslope
python 10_nonlinear_chern.py 0.5 18 12 7.114e-3 0.05,0.1,0.2 16                 # ~30 min
python 11_nonlinear_qtop.py 24 && python 11_nonlinear_qtop.py 18                 # seconds
python 12_kpoint_phases.py 0.5 18 12 1e-4,3e-4,1e-3                             # ~2 min each
python 12_kpoint_phases.py 1.0 18 12 1e-4,3e-4,1e-3
python 13_winding_model.py 0.5 18 12 3e-4 && python 13_winding_model.py 1.0 18 12 3e-4
python 14_band_path.py orm && python 14_band_path.py nl 0.5 18 12 1.669e-2      # Gamma-M-K-Gamma bands, ~17 min
python 15_gap_vs_theta.py && python make_paper_figures.py
python 22_dn_check.py <rld checkout at 82fbeef or later>   # independent DN solver: mass at chi = 0.5, 1 (~17 min) -> data/dn_check.json
python make_fig_nonlinear.py
```

| Figure | Data | Command |
|---|---|---|
| `figures/fig_theta_wall_valley.png` | valley_chern_*.csv, envelope_walls.npz, wall_supercell.npz | `python scripts/make_figures.py` |
| `figures/fig_limits_template.png` | limits_beta_correction.csv, theta_susceptibility.csv, gap_universal.csv | same |
| `figures/fig_wall_profile_damping.png` | wall_stiffness.csv, wall_profiles.npz, viscous_damping.csv | same |
| `figures/fig_nonlinear_dirac.png` | nonlinear_dirac_*.csv, nonlinear_theta_*_N24.npz, nonlinear_chern_*.npz | `python scripts/make_fig_nonlinear.py` |
| `figures/fig1_patterns_bz.png` … `fig4_wall_modes.png` (paper Figs. 1–4) | bands_path_orm.npz, bands_path_nl_chi0.5_N18.npz, gap_vs_theta.csv, nonlinear_dirac_*.csv, wall_supercell.npz | `python scripts/make_paper_figures.py` |

## Layout

`src/wavecrystal/` model, supercell, envelope (K-valley three-wave model), chern, amplitude (template equations),
wall (1D phase-field Θ walls), nonlinear (template-driven Θ ≠ 0 equilibria on Paper I's solver) · `scripts/` one script per result · `data/` outputs (CSV, NPZ) ·
`figures/` · `tests/` regression checks of the analytic results · `manuscript/`.

### Paper figures (scripts 14, 15, make_paper_figures.py)

Fig. 1 patterns at Θ = 0, π/2, π and the K triplet; Fig. 2 Γ–M–K–Γ bands (O(R) model at k_cR = 0.01 and nonlinear
χ = 0.5 equilibria at Θ = 0 and 0.39); Fig. 3 K gaps vs Θ; Fig. 4 template layout and wall modes.
Nonlinear bands (χ = 0.5, N = 18): the template pins the two Goldstone phonons at Γ to ω² = 0.052 and opens a gap
of 0.011 between the lower and upper pattern triplets along the path. The upper Dirac gap at K (0.219–0.257 at
Θ = 0.39) is a local gap: the next band comes down to 0.192 at Γ, so wall modes rely on k_y conservation
(K and Γ project to different k_y for a wall along y), as for the tilted projected gap of the O(R) model.

### k_y-projected gap of the nonlinear bands (script 16, make_fig_projected.py)

Wall along y (normal along G₁), χ = 0.5, N = 18, k_x sampled at 21 points in [0, k_c/2]; `data/projected_gap_summary.csv`.
At Θ = 0.39 the upper Dirac gap at K is 0.038 locally (0.219–0.257), but band 5 comes down to 0.219 at k_x = 0 on
the same k_y line, so the projected gap is −0.0004 at q_y = 0. It is tilted: −0.006 at q_y = −0.06, +0.004, +0.009,
+0.014 at q_y = +0.02, +0.04, +0.06 (mirror image in the K′ valley). At Θ = 0.24 and Θ = 0 it is closed at q_y = 0
(−0.012, −0.011). The lower Dirac gap is closed everywhere (−0.010 to −0.022). Open projected gaps at Θ = 0.39,
q_y = 0: bands 2|3 +0.007, 3|4 +0.035, 5|6 +0.014. So at this amplitude a wall mode is a true bound state only in the
lower part of the Dirac gap at q_y > 0; elsewhere it overlaps the k_x ≈ 0 continuum of band 5 (momentum mismatch
k_c/2) and can leak. A nonlinear wall supercell would be needed for the leakage rate.

### Leakage of the wall mode: symmetry, golden-rule estimate and coupling (scripts 17, 18)

Inputs of script 17 are the projected bands of script 16 (`data/leakage_estimate.csv`, `.json`); script 18 computes
the coupling from bulk matrix elements (`data/leakage_coupling_Th*.json`, about 4 min per state at N = 18).
Symmetry of a wall along y centred on a mirror line: translations along y (k_y), M_x combined with Θ → −Θ (keeps
k_y), M_y (k_y → −k_y), time reversal. K and K′ project to different k_y, so the valley is conserved exactly; the
wall mode is an M_x eigenstate whose eigenvalue is its chirality; the two walls (Θ: + → − and − → +) are not related
by symmetry and carry opposite chirality at K. No symmetry forbids coupling to the continuum. M_yT makes the bulk
bands even in k_x at fixed k_y, so band edges sit at k_x = 0 and k_c/2: the continuum that enters the gap is the
upper Dirac band itself (band 5) at k_x = 0, half a period from K. Its edge moves as 0.2189 + 0.175 q_y (Θ = 0.39),
the wall mode as 0.2383 ∓ v q_y with v = 0.226, so only the wall whose K mode moves against the edge is bound, for
q_y > q* = 0.048 (gap half-width m/v = 0.084); the other wall is a resonance throughout.
Width of the resonance: with the coupling Θ(x) H₁ between the doublet and the band E_e + α k_x², the full width in
ω² is γ = 2Θ₀² |Σ_n p_n T(Δk + n k_c)|² / |∂λ_c/∂k_x|, T the Fourier transform of (Θ/Θ₀) × envelope and p_n the
harmonics of the cell-periodic product of the two Bloch functions with H₁ = [A(+Θ) − A(−Θ)]/2Θ.
Sharp wall: |T|² = 4Δk²ξ³/(1 + Δk²ξ²)², γ/gap ∝ Θ². Wall smoothed over ξ: |T|² = (π²Δk²ξ³/2) sech²(πΔkξ/2).
Script 18 (χ = 0.5, N = 18): A(+Θ) and A(−Θ) have the same levels; H₁ in the Dirac doublet of H₀ = [A(+Θ) + A(−Θ)]/2
is ±0.0487 (m/Θ from the gap: 0.0490); v = 0.226 at Θ = 0.39 and 0.171 at Θ = 0.24 (ξ = 12.0, 16.9; 0.134 is the
small-amplitude value). The n = 0 coupling ratio is r = 0.90 or 0.43 depending on whether H₁ is taken at K or at k*,
but the sum over all harmonics agrees for the two orderings:

| Θ | wall with bound segment, sharp | other wall, sharp | tanh wall of width ξ |
|---|---|---|---|
| 0.39 | γ/gap = 0.07 | 0.03–0.08 | 10⁻⁵–10⁻⁴ |
| 0.24 | 0.027 | 0.011–0.024 | 10⁻⁷ |

The ratio 0.07/0.027 = 2.6 = (0.388/0.241)², the Θ² law. The viscous width at η = 5 mPa s is about the gap itself
(Q_top ≈ 1), so leakage is at most about 7% of the viscous loss. Not done: a wall supercell to confirm the envelope
treatment, and which physical wall (+ → − or − → +) has the bound segment; the formula fails within δ ≲ γ of the edge.

### Wall type and laboratory numbers (scripts 19, 20)

Script 19: the wall where Θ goes from − to + along +G₁ carries the K mode with slope −0.226 (against the band edge,
+0.175) and therefore the bound segment; in real space it is the wall whose deeper hollows point away from the wall
on both sides (for Θ > 0 the deeper hollows are displaced from the peaks along +G_j). Script 20 converts the
χ = 0.5 results to laboratory units (`data/experiment_numbers.json`): with ρ = 1324 kg/m³ and σ = 0.059 N/m the
Dirac gap at Θ = 0.39 is 5.06–5.48 Hz, ξ = 26 mm, the template 0.46 Pa per Fourier component (about 45 μT by the
flat-surface estimate δH/M_c = H/4), and Q_top = 8.7 at 1 mPa s; Q_top ∝ σ^(3/4) ρ^(1/4)/η.
The Dirac velocity grows with amplitude (0.134, 0.171, 0.226 at Θ = 0, 0.24, 0.39), so ξ = v/m is 16.9 and 12.0 at
Θ = 0.24 and 0.39; the ξ column of `nonlinear_dirac_*.csv` uses the Θ = 0 velocity and is too short by 1.3–1.7.

### Fig. 5 and the tables (make_fig5.py, make_table3.py)

`figures/fig5_bound_and_leakage.png`: (a) bands at k_y = K_y with the mismatch Δk; (b) wall modes of the two walls on
the projected band ranges, now computed to q_y = ±0.10 (`projected_chi0.5_N18_Th039_ext.npz`): the wall − → + is
bound for q_y = 0.048–0.084 (ω² = 0.2193–0.2274); (c) radiative width over the gap for five states, Θ = 0.14–0.48
(step wall 0.006, 0.028, 0.049, 0.070, 0.086; wall of width ξ below 10⁻⁴), with the viscous width at 1 mPa s.
The step-wall width follows m²/(v Δk² |∂λ_c/∂k_x|), not a pure Θ² along the template branch, because v grows with
the amplitude. `manuscript/tables.md`: Tables I–III.
