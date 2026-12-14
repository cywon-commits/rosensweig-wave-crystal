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
python make_figures.py
cd .. && python -m pytest tests
```

| Figure | Data | Command |
|---|---|---|
| `figures/fig_theta_wall_valley.png` | valley_chern_*.csv, envelope_walls.npz, wall_supercell.npz | `python scripts/make_figures.py` |
| `figures/fig_limits_template.png` | limits_beta_correction.csv, theta_susceptibility.csv, gap_universal.csv | same |
| `figures/fig_wall_profile_damping.png` | wall_stiffness.csv, wall_profiles.npz, viscous_damping.csv | same |

## Layout

`src/wavecrystal/` model, supercell, envelope (K-valley three-wave model), chern, amplitude (template equations),
wall (1D phase-field Θ walls) · `scripts/` one script per result · `data/` outputs (CSV, NPZ) ·
`figures/` · `tests/` regression checks of the analytic results · `manuscript/`.
