# Data Access Report — Lensing EXP1.0

## Chandra X-ray Data

| Field | Value |
|-------|-------|
| Observatory | Chandra X-ray Observatory |
| ObsID | 4986 |
| Target | 1E 0657-56 (Bullet Cluster) |
| Instrument | ACIS-I |
| PI | Markevitch |
| Exposure | ~87 ks (Level 2 processed) |
| Archive | Chandra Data Archive (CDA) |
| Download URL | https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/ |
| File | acisf04986N004_evt2.fits.gz |
| Downloaded | 25 March 2026 |
| Compressed size | 6.7 MB |
| Uncompressed size | 10.9 MB |
| Total events | 167,914 |
| Energy range | 143–15,331 eV |
| Pointing | RA=104.629°, DEC=-55.960° (J2000) |

## Reference Coordinates

All reference positions are in J2000 equatorial coordinates (degrees).

### Observed Lensing (κ) Peaks
- Main cluster: RA=104.6375, DEC=-55.9522
- Subcluster: RA=104.5708, DEC=-55.9419

**Sources:** Brownstein & Moffat (2007), MNRAS 382, 29; Clowe et al. (2006)

### Gas (X-ray) Peaks
- Main cluster: RA=104.6233, DEC=-55.9514
- Subcluster (bullet): RA=104.5875, DEC=-55.9447

### Galaxy Centroids (BCG/CD)
- Main cluster CD: RA=104.6342, DEC=-55.9461
- Subcluster BCG: RA=104.5833, DEC=-55.9406

**Precision note:** Coordinates are approximate, reconstructed from published tables and figures. Precision is ±2–3 arcsec. Sufficient for exploratory comparison.

## Data Processing

All data processed using standard Python scientific stack:
- astropy 7.1 (FITS I/O, WCS)
- numpy 2.2.5 (array operations)
- scipy 1.17.1 (Gaussian filtering, peak finding)
- matplotlib 3.10.3 (visualisation)

No CIAO reduction was applied — the Level 2 event file was used directly.

## Reproducibility

To reproduce this analysis:
1. Download ObsID 4986 from https://cda.harvard.edu/chaser/ (search target: 1E 0657-56)
2. Place the evt2.fits file in `data/evt2.fits`
3. Run `python pipeline.py` (or `python src/phase1.py` followed by phases 2–4)
