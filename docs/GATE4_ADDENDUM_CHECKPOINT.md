# Gate 4 Addendum Checkpoint — Lensing EXP1.0

## Phase 4: Forensic Analysis — What Does Lensing Track?

### Question
Within the data already computed in Phases 1–3, which tracer field most closely corresponds to the observed gravitational lensing (κ) peak positions?

### Four Tracers Tested

1. **Gas/X-ray surface brightness (ρ)** — broadband 0.8–4.0 keV image
2. **Temperature gradient (|∇T|)** — gradient magnitude of the hardness ratio map
3. **Transition field (Z_trans)** — |∇ρ| × |∇T|, the core hypothesis field
4. **Galaxy mask (χ)** — coherence weight map with apertures at literature BCG/CD positions

### Results

#### Offset Table (arcsec to observed κ peaks)

| Tracer | Peak | → κ_main | → κ_sub | Nearest | Offset |
|--------|------|---------|--------|---------|--------|
| Gas/X-ray (ρ) | peak 1 | 114.0" | 27.2" | κ_sub | 27.2" |
| Gas/X-ray (ρ) | peak 2 | 48.1" | 115.9" | κ_main | 48.1" |
| HR gradient (|∇T|) | peak 1 | 425.6" | 491.7" | κ_main | 425.6" |
| Transition field (Z_trans) | peak 1 | 376.9" | 268.9" | κ_sub | 268.9" |
| Galaxy mask (χ) | main | 22.9" | 128.7" | κ_main | 22.9" |
| Galaxy mask (χ) | sub | 117.0" | 25.6" | κ_sub | 25.6" |

#### Final Ranking

| Rank | Tracer | Avg offset to κ peaks |
|------|--------|----------------------:|
| **1** | **Galaxy mask (χ)** | **24.3"** |
| 2 | Gas/X-ray (ρ) | 37.7" |
| 3 | Transition field (Z_trans) | 322.9" |
| 4 | Temperature gradient (|∇T|) | 323.9" |

### Interpretation

The observed lensing signal in the Bullet Cluster most closely tracks the **collisionless galaxy component**, with an average offset of 24.3" from observed κ peaks. The X-ray gas is second at 37.7". Both shock-tracing fields (Z_trans and |∇T|) are distant at ~323", peaking at the bow shock rather than at mass concentrations.

The 285" gap between the mass-tracing group and the shock-tracing group is the key quantitative result. It is far larger than the measurement uncertainties (±2–3") and larger than the pixel scale (2"/px).

This result is consistent with Clowe et al. (2006): gravitational lensing traces total mass, which follows the collisionless component (galaxies + dark matter), not the dissipative gas or its thermodynamic transitions.

### Outputs
- `results/addendum_comparative.png` — 5-panel forensic figure
- `results/addendum_metrics.csv` — complete offset table

---
*Sealed 25 March 2026*
