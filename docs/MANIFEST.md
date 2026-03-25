# Experiment Manifest — Lensing EXP1.0

## Experiment ID
Lensing EXP1.0

## Title
Exploratory Structural Test of Transition-Field Lensing Model on the Bullet Cluster

## Hypothesis
The transition field Z_trans = |∇ρ| · |∇T|, constructed from X-ray surface brightness gradients (|∇ρ|) and hardness-ratio temperature gradients (|∇T|), produces a convergence map (κ_model) that reproduces the spatial structure of observed gravitational lensing in the Bullet Cluster.

## Pre-registered Protocol

### Dual-Run Design
- **Run A (unweighted):** κ_model_A = Z_trans / max(Z_trans). Tests pure transition physics.
- **Run B (weighted):** κ_model_B = (Z_trans × χ) / max(Z_trans × χ), where χ is a coherence weight map with χ=0.7 at galaxy positions and χ=0.05 elsewhere. Tests the full model as specified.

### Metrics (locked before data access)

**Tier 1 — Phase 1 Gate:**
- Hardness ratio coefficient of variation > 10% (gradient existence check)

**Tier 2 — Phase 3 Gate:**
- Peak offset from observed κ peaks (arcsec)
- Peak offset from gas peaks (arcsec)
- Gas-lensing offset direction reproduction
- 1D merger-axis profile comparison
- Two-lobed structure detection

**Tier 3 — Phase 4 Forensic:**
- Ranking of four tracers by proximity to observed κ peaks

### Success Criteria
- Z_trans produces concentrated (non-uniform) structure ✓
- κ_model peaks within ~30" of observed κ peaks — NOT MET
- Model reproduces two-lobed morphology offset from gas — PARTIALLY MET (Run B only)

## Data
- Chandra ObsID 4986 (public archive)
- Reference coords from Clowe et al. (2006), Brownstein & Moffat (2007)

## Result Summary
The transition field captures real shock physics but does not predict where gravitational lensing peaks. Lensing tracks the collisionless (galaxy/dark matter) component, confirming the standard interpretation.

## Team
- Geoffrey E. Thwaites — Hypothesis author
- Graham Hill — Project Director
- Claude — Lead architect, pipeline builder
- Grok — Co-designer, independent reviewer

## Date Sealed
25 March 2026
