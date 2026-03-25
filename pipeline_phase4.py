"""
Lensing EXP1.0 — Phase 4 (Forensic Addendum)
What Does the Bullet Cluster Lensing Signal Most Closely Track?
"""

import os
import sys
import pickle
import warnings
import csv

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scipy.ndimage import gaussian_filter, maximum_filter, label
from astropy.io import fits

warnings.filterwarnings("ignore")

DATA_DIR       = "data"
CHECKPOINT_DIR = "checkpoints"
RESULTS_DIR    = "results"

for d in [DATA_DIR, CHECKPOINT_DIR, RESULTS_DIR]:
    os.makedirs(d, exist_ok=True)

BROAD_FITS   = os.path.join(DATA_DIR, "broadband.fits")
HR_FITS      = os.path.join(DATA_DIR, "hardness_ratio.fits")
EVT2_PATH    = os.path.join(DATA_DIR, "evt2.fits")
KAPPA_A_FITS = os.path.join(RESULTS_DIR, "kappa_model_A.fits")

CKP_BANDS    = os.path.join(CHECKPOINT_DIR, "band_images.pkl")
CKP_CHI      = os.path.join(CHECKPOINT_DIR, "chi_map.pkl")
CKP_ADDENDUM = os.path.join(CHECKPOINT_DIR, "addendum_metrics.pkl")

FIG_ADDENDUM = os.path.join(RESULTS_DIR, "addendum_comparative.png")
CSV_METRICS  = os.path.join(RESULTS_DIR, "addendum_metrics.csv")

BIN_SIZE = 4
PIXEL_SCALE_ARCSEC = 0.492 * BIN_SIZE

REFS = {
    "kappa_obs_main": (104.6375, -55.9522),
    "kappa_obs_sub":  (104.5708, -55.9419),
    "gas_main":       (104.6233, -55.9514),
    "gas_sub":        (104.5875, -55.9447),
    "gal_main_CD":    (104.6342, -55.9461),
    "gal_sub_BCG":    (104.5833, -55.9406),
}


def get_sky_wcs():
    hdr = fits.getheader(EVT2_PATH, ext=1)
    x_col = y_col = None
    for i in range(1, 30):
        ttype = hdr.get(f"TTYPE{i}", "").strip().lower()
        if ttype == "x":
            x_col = i
        elif ttype == "y":
            y_col = i
    return {
        "crval_x": hdr.get(f"TCRVL{x_col}", 0.0),
        "crpix_x": hdr.get(f"TCRPX{x_col}", 0.0),
        "cdelt_x": hdr.get(f"TCDLT{x_col}", 1.0),
        "crval_y": hdr.get(f"TCRVL{y_col}", 0.0),
        "crpix_y": hdr.get(f"TCRPX{y_col}", 0.0),
        "cdelt_y": hdr.get(f"TCDLT{y_col}", 1.0),
    }


def get_sky_ranges():
    with open(CKP_BANDS, "rb") as f:
        ck = pickle.load(f)
    return ck["x_range"], ck["y_range"]


def radec_to_imgpix(ra, dec, wcs, x_range, y_range):
    cos_dec = np.cos(np.radians(dec))
    sky_x = wcs["crpix_x"] + (ra - wcs["crval_x"]) * cos_dec / wcs["cdelt_x"]
    sky_y = wcs["crpix_y"] + (dec - wcs["crval_y"]) / wcs["cdelt_y"]
    col = (sky_x - x_range[0]) / BIN_SIZE
    row = (sky_y - y_range[0]) / BIN_SIZE
    return col, row


def imgpix_to_radec(col, row, wcs, x_range, y_range):
    sky_x = x_range[0] + col * BIN_SIZE
    sky_y = y_range[0] + row * BIN_SIZE
    dec = wcs["crval_y"] + (sky_y - wcs["crpix_y"]) * wcs["cdelt_y"]
    cos_dec = np.cos(np.radians(dec))
    ra = wcs["crval_x"] + (sky_x - wcs["crpix_x"]) * wcs["cdelt_x"] / cos_dec
    return ra, dec


def angular_sep(ra1, dec1, ra2, dec2):
    cos_dec = np.cos(np.radians(0.5 * (dec1 + dec2)))
    dra  = (ra1 - ra2) * cos_dec * 3600.0
    ddec = (dec1 - dec2) * 3600.0
    return np.sqrt(dra**2 + ddec**2)


def find_peaks(img, threshold_frac=0.5, min_distance=10):
    img_clean = np.nan_to_num(img, nan=0.0)
    img_smooth = gaussian_filter(img_clean, sigma=2)
    threshold = threshold_frac * img_smooth.max()
    local_max = maximum_filter(img_smooth, size=min_distance * 2 + 1)
    peaks_mask = (img_smooth == local_max) & (img_smooth >= threshold)
    labeled, n_features = label(peaks_mask)
    peaks = []
    for i in range(1, n_features + 1):
        ys, xs = np.where(labeled == i)
        cy, cx = ys.mean(), xs.mean()
        val = img_smooth[int(round(cy)), int(round(cx))]
        peaks.append((cx, cy, val))
    peaks.sort(key=lambda p: -p[2])
    return peaks


def safe_log(img):
    return np.where(img > 0, np.log10(img.astype(np.float64)), np.nan)


def main():
    print("=" * 60)
    print("  Lensing EXP1.0 — Phase 4 (Forensic Addendum)")
    print("  What Does the Lensing Signal Track?")
    print("=" * 60)

    wcs = get_sky_wcs()
    x_range, y_range = get_sky_ranges()

    # ── Step 1: Load tracer fields ───────────────────────
    print("\n=== Step 1: Loading tracer fields ===")
    broad   = fits.getdata(BROAD_FITS).astype(np.float64)
    hr      = fits.getdata(HR_FITS).astype(np.float64)
    z_trans = fits.getdata(KAPPA_A_FITS).astype(np.float64)

    with open(CKP_CHI, "rb") as f:
        chi = pickle.load(f)["chi"]

    hr_filled = np.where(np.isnan(hr), 0.0, hr)
    gy, gx = np.gradient(hr_filled)
    grad_T = np.sqrt(gx**2 + gy**2)
    grad_T = gaussian_filter(grad_T, sigma=1)

    ny, nx = broad.shape
    print(f"  Image shape: {ny}×{nx}")
    print(f"  Loaded: broadband, |∇T|, Z_trans, χ map")

    ref_pix = {}
    for key, (ra, dec) in REFS.items():
        ref_pix[key] = radec_to_imgpix(ra, dec, wcs, x_range, y_range)

    # ── Step 2: Find peaks ───────────────────────────────
    print("\n=== Step 2: Finding peaks for each tracer ===")

    tracers = {
        "Gas/X-ray (ρ)":          broad,
        "HR gradient (|∇T|)":     grad_T,
        "Transition field (Z_trans)": z_trans,
    }

    tracer_peaks = {}

    for name, field in tracers.items():
        peaks = find_peaks(field, threshold_frac=0.5, min_distance=10)
        if not peaks:
            peaks = find_peaks(field, threshold_frac=0.3, min_distance=5)
        peak_list = []
        for cx, cy, val in peaks[:3]:
            ra, dec = imgpix_to_radec(cx, cy, wcs, x_range, y_range)
            peak_list.append({"col": cx, "row": cy, "val": val, "ra": ra, "dec": dec})
            print(f"  {name}: col={cx:.1f} row={cy:.1f} → RA={ra:.4f} DEC={dec:.4f} val={val:.4f}")
        tracer_peaks[name] = peak_list

    # Galaxy mask — report aperture centers directly
    gal_peaks = []
    for label_name, ref_key in [("main aperture", "gal_main_CD"), ("sub aperture", "gal_sub_BCG")]:
        ra, dec = REFS[ref_key]
        col, row = ref_pix[ref_key]
        gal_peaks.append({"col": col, "row": row, "val": 0.7, "ra": ra, "dec": dec, "label": label_name})
        print(f"  Galaxy mask ({label_name}): col={col:.1f} row={row:.1f} → RA={ra:.4f} DEC={dec:.4f}")
    tracer_peaks["Galaxy mask (χ)"] = gal_peaks

    # ── Step 3: Offset table ─────────────────────────────
    print("\n=== Step 3: Computing offset table ===")

    kappa_main_ra, kappa_main_dec = REFS["kappa_obs_main"]
    kappa_sub_ra,  kappa_sub_dec  = REFS["kappa_obs_sub"]

    table_rows = []

    for tracer_name in ["Gas/X-ray (ρ)", "HR gradient (|∇T|)", "Transition field (Z_trans)", "Galaxy mask (χ)"]:
        peaks = tracer_peaks[tracer_name]
        for i, p in enumerate(peaks):
            pra, pdec = p["ra"], p["dec"]
            off_main = angular_sep(pra, pdec, kappa_main_ra, kappa_main_dec)
            off_sub  = angular_sep(pra, pdec, kappa_sub_ra, kappa_sub_dec)
            nearest = "κ_main" if off_main <= off_sub else "κ_sub"
            nearest_off = min(off_main, off_sub)
            peak_label = p.get("label", f"peak {i+1}")
            table_rows.append({
                "tracer": tracer_name,
                "peak_label": peak_label,
                "ra": pra,
                "dec": pdec,
                "offset_kappa_main": off_main,
                "offset_kappa_sub": off_sub,
                "nearest_kappa": nearest,
                "nearest_offset": nearest_off,
            })

    # Add observed κ as reference
    table_rows.append({
        "tracer": "Observed κ (ref)",
        "peak_label": "main",
        "ra": kappa_main_ra, "dec": kappa_main_dec,
        "offset_kappa_main": 0.0, "offset_kappa_sub": angular_sep(kappa_main_ra, kappa_main_dec, kappa_sub_ra, kappa_sub_dec),
        "nearest_kappa": "self", "nearest_offset": 0.0,
    })
    table_rows.append({
        "tracer": "Observed κ (ref)",
        "peak_label": "sub",
        "ra": kappa_sub_ra, "dec": kappa_sub_dec,
        "offset_kappa_main": angular_sep(kappa_sub_ra, kappa_sub_dec, kappa_main_ra, kappa_main_dec),
        "offset_kappa_sub": 0.0,
        "nearest_kappa": "self", "nearest_offset": 0.0,
    })

    # Print table
    print(f"\n  {'Tracer':<30s} {'Peak':<16s} {'RA':>10s} {'DEC':>10s} {'→κ_main':>9s} {'→κ_sub':>9s} {'Nearest':>8s} {'Offset':>8s}")
    print("  " + "-" * 105)
    for r in table_rows:
        print(f"  {r['tracer']:<30s} {r['peak_label']:<16s} {r['ra']:10.4f} {r['dec']:10.4f} "
              f"{r['offset_kappa_main']:8.1f}\" {r['offset_kappa_sub']:8.1f}\" "
              f"{r['nearest_kappa']:>8s} {r['nearest_offset']:7.1f}\"")

    # ── Step 4: Rank tracers ─────────────────────────────
    print("\n=== Step 4: Tracer ranking ===")

    tracer_names_ranked = ["Gas/X-ray (ρ)", "HR gradient (|∇T|)", "Transition field (Z_trans)", "Galaxy mask (χ)"]

    best_for_main = []
    best_for_sub = []

    for tn in tracer_names_ranked:
        rows_for_tracer = [r for r in table_rows if r["tracer"] == tn]
        if rows_for_tracer:
            min_main = min(r["offset_kappa_main"] for r in rows_for_tracer)
            min_sub  = min(r["offset_kappa_sub"]  for r in rows_for_tracer)
            best_for_main.append((tn, min_main))
            best_for_sub.append((tn, min_sub))

    best_for_main.sort(key=lambda x: x[1])
    best_for_sub.sort(key=lambda x: x[1])

    print("\n  Ranking by proximity to κ_main:")
    for rank, (tn, off) in enumerate(best_for_main, 1):
        print(f"    {rank}. {tn:<35s} {off:.1f}\"")

    print("\n  Ranking by proximity to κ_sub:")
    for rank, (tn, off) in enumerate(best_for_sub, 1):
        print(f"    {rank}. {tn:<35s} {off:.1f}\"")

    overall = []
    for tn in tracer_names_ranked:
        rows_for_tracer = [r for r in table_rows if r["tracer"] == tn]
        if rows_for_tracer:
            min_to_any = min(r["nearest_offset"] for r in rows_for_tracer)
            avg_best = (min(r["offset_kappa_main"] for r in rows_for_tracer) +
                        min(r["offset_kappa_sub"] for r in rows_for_tracer)) / 2
            overall.append((tn, avg_best, min_to_any))

    overall.sort(key=lambda x: x[1])
    print("\n  Overall ranking (avg of best offset to each κ peak):")
    for rank, (tn, avg, nearest) in enumerate(overall, 1):
        print(f"    {rank}. {tn:<35s} avg={avg:.1f}\"  best_single={nearest:.1f}\"")

    winner = overall[0][0]
    print(f"\n  → Best predictor of observed lensing: {winner}")

    # ── Step 5: Forensic figure ──────────────────────────
    print("\n=== Step 5: Creating forensic comparison figure ===")

    fig, axes = plt.subplots(1, 5, figsize=(22, 4.5))
    fig.suptitle(
        "Bullet Cluster — Forensic Comparison: Which Tracer Best Predicts Lensing?",
        fontsize=12, fontweight="bold", y=1.02,
    )

    tracer_data = [
        ("Gas/X-ray (ρ)",              safe_log(broad), "inferno"),
        ("HR gradient (|∇T|)",         grad_T,          "plasma"),
        ("Transition field (Z_trans)", z_trans,          "hot"),
        ("Galaxy mask (χ)",            chi,              "RdYlBu_r"),
    ]

    # Determine consistent spatial extent from reference points
    all_cols = [ref_pix[k][0] for k in ref_pix]
    all_rows = [ref_pix[k][1] for k in ref_pix]
    margin = 80
    xlim = (min(all_cols) - margin, max(all_cols) + margin)
    ylim = (min(all_rows) - margin, max(all_rows) + margin)

    for idx, (name, data, cmap) in enumerate(tracer_data):
        ax = axes[idx]
        valid = data[~np.isnan(data)] if np.any(np.isnan(data)) else data.ravel()
        vmin, vmax = np.percentile(valid, [2, 98]) if len(valid) > 0 else (0, 1)
        ax.imshow(data, origin="lower", aspect="equal", cmap=cmap,
                  vmin=vmin, vmax=vmax, interpolation="nearest")

        # Reference markers
        for key, color, marker, sz in [
            ("kappa_obs_main", "dodgerblue", "*", 120),
            ("kappa_obs_sub",  "dodgerblue", "*", 120),
            ("gas_main",       "red", "x", 80),
            ("gas_sub",        "red", "x", 80),
            ("gal_main_CD",    "lime", "D", 50),
            ("gal_sub_BCG",    "lime", "D", 50),
        ]:
            c, r = ref_pix[key]
            ax.scatter([c], [r], c=color, marker=marker, s=sz,
                       edgecolors="white", linewidths=0.4, zorder=10)

        # Tracer's own peak in yellow
        for p in tracer_peaks[name][:2]:
            ax.scatter([p["col"]], [p["row"]], c="yellow", marker="o", s=100,
                       edgecolors="black", linewidths=1.0, zorder=11)

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_title(name, fontsize=9, pad=4)
        ax.set_xlabel("x (px)", fontsize=7)
        if idx == 0:
            ax.set_ylabel("y (px)", fontsize=7)
        ax.tick_params(labelsize=6)

    # Panel 5: text summary
    ax5 = axes[4]
    ax5.axis("off")
    ax5.set_title("Ranking Summary", fontsize=9, pad=4)

    lines = ["OFFSET TABLE (arcsec to nearest κ peak)", ""]
    for r in table_rows:
        if r["tracer"] == "Observed κ (ref)":
            continue
        lines.append(f"{r['tracer'][:28]:<28s} {r['peak_label'][:12]:<12s} → {r['nearest_kappa']:>6s} {r['nearest_offset']:6.1f}\"")

    lines.append("")
    lines.append("OVERALL RANKING (avg best offset)")
    for rank, (tn, avg, nearest) in enumerate(overall, 1):
        marker = " ← BEST" if rank == 1 else ""
        lines.append(f"  {rank}. {tn[:30]:<30s} {avg:6.1f}\"{marker}")

    lines.append("")
    lines.append(f"Best predictor: {winner}")

    text = "\n".join(lines)
    ax5.text(0.02, 0.98, text, transform=ax5.transAxes, fontsize=5.5,
             verticalalignment="top", fontfamily="monospace",
             bbox=dict(boxstyle="round,pad=0.3", fc="lightyellow", alpha=0.9))

    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker="*", color="w", markerfacecolor="dodgerblue", markersize=10, label="Obs κ peaks"),
        Line2D([0], [0], marker="x", color="w", markerfacecolor="red", markeredgecolor="red", markersize=8, label="Gas peaks"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="lime", markersize=7, label="Galaxy centroids"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="yellow", markeredgecolor="black", markersize=8, label="Tracer peak"),
    ]
    fig.legend(handles=legend_elements, loc="lower center", ncol=4, fontsize=7,
               frameon=True, bbox_to_anchor=(0.5, -0.02))

    plt.tight_layout(rect=[0, 0.04, 1, 0.98])
    plt.savefig(FIG_ADDENDUM, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved {FIG_ADDENDUM}")

    # ── Step 6: Save metrics ─────────────────────────────
    print("\n=== Step 6: Saving metrics ===")

    with open(CSV_METRICS, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "tracer", "peak_label", "ra", "dec",
            "offset_kappa_main", "offset_kappa_sub",
            "nearest_kappa", "nearest_offset",
        ])
        writer.writeheader()
        for r in table_rows:
            writer.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"  Saved {CSV_METRICS}")

    addendum_data = {
        "table_rows": table_rows,
        "ranking_main": best_for_main,
        "ranking_sub": best_for_sub,
        "ranking_overall": overall,
        "winner": winner,
    }
    with open(CKP_ADDENDUM, "wb") as f:
        pickle.dump(addendum_data, f)
    print(f"  Saved {CKP_ADDENDUM}")

    # ── Summary ──────────────────────────────────────────
    print("\n" + "=" * 60)
    print("  PHASE 4 (FORENSIC) SUMMARY")
    print("=" * 60)
    print(f"  Best predictor of observed lensing: {winner}")
    print(f"  Overall ranking:")
    for rank, (tn, avg, nearest) in enumerate(overall, 1):
        print(f"    {rank}. {tn:<35s} avg offset = {avg:.1f}\"")
    print(f"\n  Figure: {FIG_ADDENDUM}")
    print(f"  Metrics: {CSV_METRICS}")
    print("=" * 60)
    print("  Phase 4 pipeline completed successfully.")


if __name__ == "__main__":
    main()
