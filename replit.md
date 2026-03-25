# Lensing EXP1.0 — Bullet Cluster Lensing Pipeline

## Project Overview
A scientific Python pipeline for gravitational lensing analysis of the Bullet Cluster (1E 0657-56) using Chandra X-ray Observatory data. Computes transition fields and convergence (κ) model maps.

## Stack
- **Language**: Python 3.11
- **Key packages**: astropy, numpy, scipy, matplotlib, pandas, requests

## Structure
```
pipeline.py              # Phase 1: download, band images, hardness ratio
pipeline_phase2.py       # Phase 2: transition field, galaxy mask, κ models
data/                    # Downloaded FITS files (gitignored)
checkpoints/             # Pickled intermediate products (gitignored)
results/                 # Output FITS + diagnostic PNGs (gitignored)
phase1_diagnostic.png    # Phase 1 6-panel plot
```

## Phase 1 (pipeline.py)
1. Download Chandra evt2.fits for ObsID 4986
2. Inspect event file — columns, WCS, energy range, pointing
3. Create broadband (0.8–4 keV), soft (0.5–2 keV), hard (2–8 keV) images
4. Compute hardness ratio T_proxy = hard/soft, mask soft<5, smooth σ=2
5. Verify |∇T_proxy| is non-uniform
6. Produce 6-panel diagnostic PNG

## Phase 2 (pipeline_phase2.py)
1. Load Phase 1 broadband + HR products
2. Compute |∇ρ| and |∇T| gradients (smooth σ=1)
3. Construct transition field Z_trans = |∇ρ| × |∇T|
4. Run A: κ_model_A = Z_trans (unweighted)
5. Build galaxy mask χ(x,y) with apertures at known cluster/subcluster positions
6. Run B: κ_model_B = Z_trans × χ (weighted)
7. Produce construction (2×3) and comparison (1×3) diagnostic plots

## Key Results
- ObsID 4986: 167,914 events, RA=104.629°, DEC=-55.960°
- Hardness ratio CV=137% — meaningful spatial structure confirmed
- Z_trans concentrates at bow shock; 355 pixels > 0.1, 36 pixels > 0.5
- κ_A peak offset from gas peak: ~547 arcsec
- κ_B peak offset from gas peak: ~359 arcsec

## Run
```bash
python pipeline.py       # runs Phase 1 then Phase 2
python pipeline_phase2.py  # run Phase 2 alone (needs Phase 1 products)
```
