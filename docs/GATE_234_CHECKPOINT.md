# Gate 2/3/4 Checkpoint Report — Lensing EXP1.0

## Gate 1 — Phase 1: Hardness Ratio Verification
**Status: PASSED**

- Hardness ratio range: 0.115–0.749 (smoothed)
- |∇T_proxy| coefficient of variation: 137% (threshold: >10%)
- Meaningful spatial structure confirmed — gradients are non-zero and concentrated
- Total events: 167,914 | Energy: 143–15,331 eV

## Gate 2 — Phase 2: Transition Field Construction
**Status: PASSED (structure exists, but mislocated)**

- Z_trans = |∇ρ| × |∇T| produces concentrated structure
- 355 pixels above 10% of max, 36 pixels above 50%
- Z_trans peaks at the bow shock transition zone, NOT at galaxy/mass locations
- Run A (unweighted): peak at col=202, row=348 — offset 547" from gas peak
- Run B (weighted): peak at col=299, row=458 — offset 359" from gas peak
- Run B shifts peaks toward galaxy apertures (by χ construction)

**Key finding:** The transition field is physically real but traces shock physics, not mass.

## Gate 3 — Phase 3: Tier 2 Metrics
**Status: COMPLETED**

### Run A vs Observed κ
| Metric | Value |
|--------|-------|
| Offset from obs κ_main | 376.9" |
| Offset from obs κ_sub | 268.9" |
| Nearest feature | Obs κ sub (269") |
| Two-lobed | Yes (4 peaks) |

### Run B vs Observed κ
| Metric | Value |
|--------|-------|
| Offset from obs κ_main | 21.8" |
| Offset from obs κ_sub | 121.9" |
| Nearest feature | Gas main (13") |
| Two-lobed | Yes (4 peaks) |

**Assessment:** Run B's primary peak is close to observed κ_main (21.8"), but this is driven by the χ weighting placing galaxy apertures at literature positions — essentially, the model works near κ_main because we told it where the galaxies are. The subcluster peak offset (122") remains large.

## Gate 4 — Phase 4: Forensic Addendum
**Status: COMPLETED**

### Tracer Ranking (by avg offset to observed κ peaks)
| Rank | Tracer | Avg offset |
|------|--------|-----------|
| 1 | Galaxy mask (χ) | 24.3" |
| 2 | Gas/X-ray (ρ) | 37.7" |
| 3 | Transition field (Z_trans) | 322.9" |
| 4 | Temperature gradient (|∇T|) | 323.9" |

**Conclusion:** Lensing most closely tracks the collisionless galaxy component. The 285" gap between tracers #2 and #3 is unambiguous — shock-tracing fields do not predict lensing peaks.

## Overall Verdict
The transition-field hypothesis produces real physical structure but does not reproduce observed gravitational lensing. The pipeline operated correctly, metrics were pre-registered, and the result is recorded honestly.

---
*Checkpoint reviewed and sealed 25 March 2026*
