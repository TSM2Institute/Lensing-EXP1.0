# Lensing EXP1.0 — Bullet Cluster Exploratory Test

**TSM2 Institute for Cosmology**  
**Status:** Completed and sealed  
**Date:** 25 March 2026  

## Purpose

Exploratory structural test of an alternative lensing model using Bullet Cluster (1E 0657-56) data. Tests whether a transition-based field model (Z_trans = |∇ρ| · |∇T|) can reproduce observed gravitational lensing structure.

## Result

The transition field produces real, concentrated structure at the Bullet Cluster's bow shock front. However, observed gravitational lensing peaks at the galaxy/mass concentrations, not at the shock. The transition field and lensing signal trace different physical phenomena.

**Tracer ranking by proximity to observed κ peaks:**

| Rank | Tracer | Avg offset to κ peaks |
|------|--------|----------------------:|
| 1 | Galaxy/collisionless component | 24.3" |
| 2 | Gas/X-ray surface brightness | 37.7" |
| 3 | Transition field (Z_trans) | 322.9" |
| 4 | Temperature gradient (|∇T|) | 323.9" |

The gap between the mass-tracing group (~24–38") and the shock-tracing group (~323") is approximately 285 arcseconds. The result is unambiguous.

## Protocol

- **Co-designed** by Claude and Grok with three planning iterations before build
- **Dual-run protocol:** Run A (unweighted Z_trans) tests the core physics; Run B (weighted Z_trans × χ) tests the full model as specified
- **Pre-registered** metrics and comparison protocol locked in manifest before data was touched
- **Four checkpoint gates** reviewed independently by both platforms
- All results committed regardless of outcome

## Pipeline Phases

| Phase | Description | Status |
|-------|------------|--------|
| 1 | Chandra data download, band images, hardness ratio verification | ✓ |
| 2 | Gradient computation, Z_trans construction, Run A and Run B κ_model maps | ✓ |
| 3 | Tier 2 metrics, reference coordinates, final comparison | ✓ |
| 4 | Forensic addendum — tracer ranking against observed κ | ✓ |

## Repository Structure

```
├── README.md                    ← This file
├── .gitignore                   ← Excludes data/, checkpoints/, large files
├── src/                         ← Pipeline source code
│   ├── phase1.py
│   ├── phase2.py
│   ├── phase3.py
│   └── phase4.py
├── results/                     ← Output figures (PNGs committed)
│   ├── phase1_diagnostic.png
│   ├── phase2_construction.png
│   ├── phase2_comparison.png
│   ├── phase3_final_comparison.png
│   ├── addendum_comparative.png
│   └── addendum_metrics.csv
├── docs/
│   ├── DATA_ACCESS_REPORT.md
│   ├── MANIFEST.md
│   ├── GATE_234_CHECKPOINT.md
│   └── GATE4_ADDENDUM_CHECKPOINT.md
├── data/                        ← NOT committed (gitignored)
└── checkpoints/                 ← NOT committed (gitignored)
```

## Data

Chandra X-ray data (obsID 4986) downloaded from the public Chandra Data Archive. Observed κ reference coordinates from Brownstein & Moffat (2007), MNRAS 382, 29. Galaxy positions from Clowe et al. (2006).

Raw data files are not included in this repository (too large for git). To reproduce, download obsID 4986 from https://cda.harvard.edu/chaser/ and run the pipeline phases in order.

## Team

- **Geoffrey E. Thwaites** — Hypothesis author, TSM2 Institute Director
- **Graham Hill** — Project Director
- **Claude** — Lead architect, pipeline builder
- **Grok** — Co-designer, independent reviewer

## License

Internal use — TSM2 Institute for Cosmology Ltd.

---

*"Pipeline is honest. We record what we see."*
