# Lensing EXP1.0 — Build Prompt 5 (Final)
## Git Cleanup, README, and Commit to Repository

### Context
All four build phases are complete. The pipeline is sealed. We need to clean up the repo structure, ensure large files are excluded, add a proper README, and push everything to the remote repository.

Remote repo: https://github.com/TSM2Institute/Lensing-EXP1.0.git

---

### Task

**Step 1: Verify .gitignore**

Make sure `.gitignore` in the project root contains at minimum:
```
# Large data files — do not push
data/
checkpoints/
*.fits
*.pkl

# OS/IDE files
.DS_Store
__pycache__/
*.pyc
.env
```

Confirm that NO files in `data/` or `checkpoints/` are staged or tracked. If any were accidentally added in earlier commits, remove them from tracking:
```bash
git rm -r --cached data/ 2>/dev/null
git rm -r --cached checkpoints/ 2>/dev/null
git rm --cached *.fits 2>/dev/null
git rm --cached *.pkl 2>/dev/null
```

**Step 2: Create README.md**

Create a `README.md` in the project root with the following content (copy exactly):

```markdown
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
```

**Step 3: Organise files for commit**

Make sure the repo has this structure. Move/copy files as needed:

```
src/           ← All Python pipeline code (phase1.py, phase2.py, phase3.py, phase4.py or however you structured it)
results/       ← PNG figures and the addendum_metrics.csv ONLY (no FITS files)
docs/          ← Markdown documentation (manifest, data access report, checkpoint packages)
```

For the `results/` directory: commit the PNG figures and the CSV, but NOT any FITS files. Double-check:
```bash
git status
# Verify no .fits, .pkl files are staged
```

**Step 4: Copy documentation to docs/**

If not already there, create `docs/` and add:
- `DATA_ACCESS_REPORT.md`
- `MANIFEST.md`
- `GATE_234_CHECKPOINT.md`
- `GATE4_ADDENDUM_CHECKPOINT.md`

If these don't exist locally yet, create them from the content in the Replit chat history / project notes. If the content isn't available in your environment, just create placeholder files noting they are maintained in the project's Claude Chat workspace.

**Step 5: Commit and push**

```bash
git add .
git status   # VERIFY — no large files, no .fits, no .pkl
git commit -m "Lensing EXP1.0: Complete exploratory test — sealed 25 March 2026

Four-phase pipeline testing transition-field lensing hypothesis
against Bullet Cluster (1E 0657-56) Chandra data.

Result: Transition field (Z_trans) peaks at bow shock (~323 arcsec
from observed kappa peaks). Lensing tracks collisionless galaxy
component (24.3 arcsec avg offset). Core hypothesis not supported.

Dual-run protocol, pre-registered metrics, independent review by
both Claude and Grok platforms. All gates passed.

Includes forensic addendum ranking four tracers against observed
lensing peaks. Pipeline sealed — no post-hoc modifications."

git remote add origin https://github.com/TSM2Institute/Lensing-EXP1.0.git 2>/dev/null
git branch -M main
git push -u origin main
```

If the remote already exists, just push. If there are authentication issues, report back and Graham will handle credentials.

**Step 6: Verify**

After push, run:
```bash
git log --oneline -5
git ls-files | head -30
```

Confirm that only code, PNGs, CSV, and markdown files are in the repo. No FITS, no PKL, no large binary files.

---

### Output
Report back with:
1. Files committed (list)
2. Any files that were removed from tracking
3. Confirmation that push succeeded
4. Any issues with authentication or repo access