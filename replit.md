# Lensing EXP1.0 — Bullet Cluster Lensing Pipeline

## Project Overview
A scientific Python pipeline for gravitational lensing analysis of the Bullet Cluster (1E 0657-56) using Chandra X-ray Observatory data. Constructs convergence (κ) model maps from X-ray transition fields and compares them against published observational reference points.

## Stack
- **Language**: Python 3.11
- **Key packages**: astropy, numpy, scipy, matplotlib, pandas, requests

## Structure
```
pipeline.py              # Phase 1: download, band images, hardness ratio (chains → P2 → P3)
pipeline_phase2.py       # Phase 2: transition field, galaxy mask, κ models
pipeline_phase3.py       # Phase 3: Tier 2 metrics, reference coords, final comparison
data/                    # Downloaded FITS files (gitignored)
checkpoints/             # Pickled intermediate products (gitignored)
results/                 # Output FITS + diagnostic PNGs (gitignored)
```

## Phases
### Phase 1: X-ray data & hardness ratio
- Download Chandra evt2.fits (ObsID 4986), create band images, compute HR proxy, verify gradients

### Phase 2: Transition field & κ models
- Z_trans = |∇ρ| × |∇T|, Run A (unweighted), Run B (χ-weighted with galaxy apertures)

### Phase 3: Metrics & comparison
- Published reference coords (Clowe 2006, Brownstein 2007), peak offsets, 1D merger-axis profiles
- Run B primary peak is 21.8" from observed κ_main — close agreement
- Run A peaks at the bow shock, not at galaxy/mass locations

## Run
```bash
python pipeline.py          # runs all 3 phases in sequence
python pipeline_phase2.py   # Phase 2 standalone
python pipeline_phase3.py   # Phase 3 standalone
```
