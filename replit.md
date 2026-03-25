# Lensing EXP1.0 — Bullet Cluster Lensing Pipeline

## Project Overview
A scientific Python pipeline for gravitational lensing analysis of the Bullet Cluster (1E 0657-56) using Chandra X-ray Observatory data. Constructs convergence (κ) model maps from X-ray transition fields and forensically compares tracers against published lensing observations.

## Stack
- **Language**: Python 3.11
- **Key packages**: astropy, numpy, scipy, matplotlib, pandas, requests

## Structure
```
pipeline.py              # Phase 1: download, band images, hardness ratio (chains all phases)
pipeline_phase2.py       # Phase 2: transition field, galaxy mask, κ models
pipeline_phase3.py       # Phase 3: Tier 2 metrics, reference coords, final comparison
pipeline_phase4.py       # Phase 4: forensic addendum — tracer ranking
data/                    # Downloaded FITS files (gitignored)
checkpoints/             # Pickled intermediate products (gitignored)
results/                 # Output FITS, PNGs, CSV (gitignored)
```

## Phases
1. **Phase 1**: X-ray data download, band images, hardness ratio verification
2. **Phase 2**: Z_trans = |∇ρ|×|∇T|, Run A (unweighted), Run B (χ-weighted)
3. **Phase 3**: Published reference coords, Tier 2 offset metrics, 1D merger profiles
4. **Phase 4**: Forensic comparison — ranking all 4 tracers against observed κ peaks

## Key Results
- Galaxy mask (χ) best predicts lensing: avg 24.3" offset from observed κ peaks
- Gas/X-ray (ρ) is second: avg 37.7" offset
- Transition field (Z_trans) and |∇T| peak at shock, ~323" from κ peaks
- Lensing tracks the collisionless (galaxy) component, not gas or shock physics

## Run
```bash
python pipeline.py   # runs all 4 phases in sequence
```
