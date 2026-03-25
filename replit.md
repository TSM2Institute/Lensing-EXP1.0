# Lensing EXP1.0 — Phase 1 Pipeline

## Project Overview
A scientific Python pipeline for gravitational lensing analysis of the Bullet Cluster (1E 0657-56) using Chandra X-ray Observatory data.

## Stack
- **Language**: Python 3.11
- **Key packages**: astropy, numpy, scipy, matplotlib, pandas

## Structure
```
pipeline.py          # Main pipeline script (all 6 steps)
data/                # Downloaded FITS files and band images
checkpoints/         # Intermediate pickled products
outputs/             # Auxiliary outputs
phase1_diagnostic.png  # 6-panel diagnostic figure (output)
```

## Pipeline Steps
1. Download Chandra evt2.fits for ObsID 4986 (Bullet Cluster)
2. Inspect event file — columns, WCS, energy range, pointing
3. Create broadband (0.8–4 keV), soft (0.5–2 keV), hard (2–8 keV) images (bin=4 px)
4. Compute hardness ratio map T_proxy = hard/soft, mask soft<5, smooth σ=2
5. Verify |∇T_proxy| is non-uniform (critical check)
6. Produce 6-panel diagnostic PNG at 300 dpi

## Checkpoints
- `checkpoints/evt2_raw.pkl` — event metadata
- `checkpoints/band_images.pkl` — three band images
- `checkpoints/hardness_ratio.pkl` — smoothed HR map

## Run
```bash
python pipeline.py
```
