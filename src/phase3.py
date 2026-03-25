"""
Lensing EXP1.0 — Phase 3 Pipeline
Tier 2 Metrics, Reference Coordinates, and Final Comparison Package
Target: Bullet Cluster (1E 0657-56), ObsID 4986
"""

import os
import sys
import pickle
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scipy.ndimage import gaussian_filter, label, maximum_filter
from astropy.io import fits

warnings.filterwarnings("ignore")

DATA_DIR       = "data"
CHECKPOINT_DIR = "checkpoints"
RESULTS_DIR    = "results"

for d in [DATA_DIR, CHECKPOINT_DIR, RESULTS_DIR]:
    os.makedirs(d, exist_ok=True)

BROAD_FITS   = os.path.join(DATA_DIR, "broadband.fits")
EVT2_PATH    = os.path.join(DATA_DIR, "evt2.fits")
KAPPA_A_FITS = os.path.join(RESULTS_DIR, "kappa_model_A.fits")
KAPPA_B_FITS = os.path.join(RESULTS_DIR, "kappa_model_B.fits")

CKP_BANDS    = os.path.join(CHECKPOINT_DIR, "band_images.pkl")
CKP_REFCOORD = os.path.join(CHECKPOINT_DIR, "reference_coords.pkl")
CKP_METRICS  = os.path.join(CHECKPOINT_DIR, "metrics.pkl")

FIG_FINAL    = os.path.join(RESULTS_DIR, "phase3_final_comparison.png")

BIN_SIZE = 4
PIXEL_SCALE_ARCSEC = 0.492 * BIN_SIZE

# ──────────────────────────────────────────────────────────────
# Step 1: Observational reference points (J2000 degrees)
# ──────────────────────────────────────────────────────────────
REFS = {
    "kappa_obs_main": (104.6375, -55.9522),
    "kappa_obs_sub":  (104.5708, -55.9419),
    "gas_main":       (104.6233, -55.9514),
    "gas_sub":        (104.5875, -55.9447),
    "gal_main_CD":    (104.6342, -55.9461),
    "gal_sub_BCG":    (104.5833, -55.9406),
}

LABELS = {
    "kappa_obs_main": "Obs κ main",
    "kappa_obs_sub":  "Obs κ sub",
    "gas_main":       "Gas main",
    "gas_sub":        "Gas sub (bullet)",
    "gal_main_CD":    "CD galaxy (main)",
    "gal_sub_BCG":    "BCG (sub)",
}


def get_sky_wcs():
    """Extract sky-pixel WCS from evt2 header (TCRVLn etc)."""
    hdr = fits.getheader(EVT2_PATH, ext=1)
    x_col = y_col = None
    for i in range(1, 30):
        ttype = hdr.get(f"TTYPE{i}", "").strip().lower()
        if ttype == "x":
            x_col = i
        elif ttype == "y":
            y_col = i
    wcs = {
        "crval_x": hdr.get(f"TCRVL{x_col}", 0.0),
        "crpix_x": hdr.get(f"TCRPX{x_col}", 0.0),
        "cdelt_x": hdr.get(f"TCDLT{x_col}", 1.0),
        "crval_y": hdr.get(f"TCRVL{y_col}", 0.0),
        "crpix_y": hdr.get(f"TCRPX{y_col}", 0.0),
        "cdelt_y": hdr.get(f"TCDLT{y_col}", 1.0),
    }
    return wcs


def get_sky_ranges():
    with open(CKP_BANDS, "rb") as f:
        ck = pickle.load(f)
    return ck["x_range"], ck["y_range"]


def radec_to_imgpix(ra, dec, wcs, x_range, y_range):
    """RA/DEC → binned image pixel (col, row)."""
    cos_dec = np.cos(np.radians(dec))
    delta_ra  = (ra - wcs["crval_x"]) * cos_dec
    delta_dec = (dec - wcs["crval_y"])
    sky_x = wcs["crpix_x"] + delta_ra  / wcs["cdelt_x"]
    sky_y = wcs["crpix_y"] + delta_dec / wcs["cdelt_y"]
    col = (sky_x - x_range[0]) / BIN_SIZE
    row = (sky_y - y_range[0]) / BIN_SIZE
    return col, row


def imgpix_to_radec(col, row, wcs, x_range, y_range):
    """Binned image pixel → RA/DEC."""
    sky_x = x_range[0] + col * BIN_SIZE
    sky_y = y_range[0] + row * BIN_SIZE
    delta_sky_x = sky_x - wcs["crpix_x"]
    delta_sky_y = sky_y - wcs["crpix_y"]
    dec = wcs["crval_y"] + delta_sky_y * wcs["cdelt_y"]
    cos_dec = np.cos(np.radians(dec))
    ra = wcs["crval_x"] + delta_sky_x * wcs["cdelt_x"] / cos_dec
    return ra, dec


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    """Small-angle angular separation in arcsec."""
    cos_dec = np.cos(np.radians(0.5 * (dec1 + dec2)))
    dra  = (ra1 - ra2) * cos_dec * 3600.0
    ddec = (dec1 - dec2) * 3600.0
    return np.sqrt(dra**2 + ddec**2)


def offset_direction(ra_from, dec_from, ra_to, dec_to):
    """Return (delta_RA_arcsec, delta_DEC_arcsec) from → to."""
    cos_dec = np.cos(np.radians(0.5 * (dec_from + dec_to)))
    dra  = (ra_to - ra_from) * cos_dec * 3600.0
    ddec = (dec_to - dec_from) * 3600.0
    return dra, ddec


def find_peaks(img, threshold_frac=0.5, min_distance=10):
    """Find local peaks above threshold_frac * max."""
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


def extract_1d_profile(img, col0, row0, col1, row1, n_samples=200):
    """Extract 1D profile along a line between two points."""
    cols = np.linspace(col0, col1, n_samples)
    rows = np.linspace(row0, row1, n_samples)
    from scipy.ndimage import map_coordinates
    profile = map_coordinates(np.nan_to_num(img, nan=0.0),
                               [rows, cols], order=1, mode="nearest")
    return profile


def safe_log(img):
    return np.where(img > 0, np.log10(img.astype(np.float64)), np.nan)


def main():
    print("=" * 60)
    print("  Lensing EXP1.0 — Phase 3 Pipeline")
    print("  Tier 2 Metrics & Final Comparison")
    print("=" * 60)

    # ── Load data ────────────────────────────────────────
    broad   = fits.getdata(BROAD_FITS).astype(np.float64)
    kappa_A = fits.getdata(KAPPA_A_FITS).astype(np.float64)
    kappa_B = fits.getdata(KAPPA_B_FITS).astype(np.float64)
    wcs = get_sky_wcs()
    x_range, y_range = get_sky_ranges()
    ny, nx = broad.shape
    print(f"  Image shape: {broad.shape}")

    # ── Step 2: Convert reference points ─────────────────
    print("\n=== Step 2: Reference point pixel positions ===")
    ref_pixels = {}
    print(f"  {'Name':<22s}  {'RA':>10s}  {'DEC':>10s}  {'col':>7s}  {'row':>7s}  {'in bounds?'}")
    for key, (ra, dec) in REFS.items():
        col, row = radec_to_imgpix(ra, dec, wcs, x_range, y_range)
        in_bounds = 0 <= col < nx and 0 <= row < ny
        ref_pixels[key] = (col, row)
        status = "✓" if in_bounds else "✗ OUT"
        print(f"  {LABELS[key]:<22s}  {ra:10.4f}  {dec:10.4f}  {col:7.1f}  {row:7.1f}  {status}")

    with open(CKP_REFCOORD, "wb") as f:
        pickle.dump({"refs_radec": REFS, "refs_pixel": ref_pixels, "wcs": wcs}, f)
    print(f"  Checkpoint saved: {CKP_REFCOORD}")

    # ── Step 3: Find κ model peaks ───────────────────────
    print("\n=== Step 3: κ model peaks ===")
    metrics = {}

    for run_name, kappa in [("A", kappa_A), ("B", kappa_B)]:
        print(f"\n  Run {run_name}:")
        peaks = find_peaks(kappa, threshold_frac=0.5, min_distance=10)
        if not peaks:
            peaks = find_peaks(kappa, threshold_frac=0.3, min_distance=5)
        print(f"    Found {len(peaks)} peaks above 50% of max")

        peak_info = []
        for i, (cx, cy, val) in enumerate(peaks[:5]):
            ra, dec = imgpix_to_radec(cx, cy, wcs, x_range, y_range)
            print(f"    Peak {i+1}: col={cx:.1f} row={cy:.1f} val={val:.4f} → RA={ra:.4f} DEC={dec:.4f}")
            peak_info.append({"col": cx, "row": cy, "val": val, "ra": ra, "dec": dec})

        metrics[f"run_{run_name}"] = {"peaks": peak_info}

    # ── Step 4: Tier 2 metrics ───────────────────────────
    print("\n=== Step 4: Tier 2 Metrics ===")

    for run_name in ["A", "B"]:
        run = metrics[f"run_{run_name}"]
        peaks = run["peaks"]
        if not peaks:
            print(f"  Run {run_name}: NO PEAKS FOUND")
            continue

        primary = peaks[0]
        pra, pdec = primary["ra"], primary["dec"]

        # Offset from observed κ peaks
        for ref_key in ["kappa_obs_main", "kappa_obs_sub"]:
            rra, rdec = REFS[ref_key]
            sep = angular_sep_arcsec(pra, pdec, rra, rdec)
            run[f"offset_{ref_key}"] = sep
            print(f"  Run {run_name} primary → {LABELS[ref_key]}: {sep:.1f}\"")

        # Offset from gas peaks
        for ref_key in ["gas_main", "gas_sub"]:
            rra, rdec = REFS[ref_key]
            sep = angular_sep_arcsec(pra, pdec, rra, rdec)
            run[f"offset_{ref_key}"] = sep
            print(f"  Run {run_name} primary → {LABELS[ref_key]}: {sep:.1f}\"")

        # Nearest feature
        nearest_name = None
        nearest_dist = 1e9
        for ref_key, (rra, rdec) in REFS.items():
            sep = angular_sep_arcsec(pra, pdec, rra, rdec)
            if sep < nearest_dist:
                nearest_dist = sep
                nearest_name = LABELS[ref_key]
        run["nearest_feature"] = nearest_name
        run["nearest_dist"] = nearest_dist
        print(f"  Run {run_name} nearest feature: {nearest_name} ({nearest_dist:.1f}\")")

        # Gas-lensing offset reproduction
        for cluster in ["main", "sub"]:
            gas_key = f"gas_{cluster}"
            kappa_key = f"kappa_obs_{cluster}"
            gas_ra, gas_dec = REFS[gas_key]
            kobs_ra, kobs_dec = REFS[kappa_key]

            obs_dra, obs_ddec = offset_direction(gas_ra, gas_dec, kobs_ra, kobs_dec)
            mod_dra, mod_ddec = offset_direction(gas_ra, gas_dec, pra, pdec)

            obs_angle = np.degrees(np.arctan2(obs_ddec, obs_dra))
            mod_angle = np.degrees(np.arctan2(mod_ddec, mod_dra))
            angle_diff = abs(obs_angle - mod_angle)
            if angle_diff > 180:
                angle_diff = 360 - angle_diff

            obs_mag = np.sqrt(obs_dra**2 + obs_ddec**2)
            mod_mag = np.sqrt(mod_dra**2 + mod_ddec**2)

            run[f"gas_lensing_offset_{cluster}"] = {
                "obs_offset": obs_mag,
                "mod_offset": mod_mag,
                "obs_angle": obs_angle,
                "mod_angle": mod_angle,
                "angle_diff": angle_diff,
                "same_direction": angle_diff < 45,
            }
            direction_str = "SAME" if angle_diff < 45 else f"DIFFERENT ({angle_diff:.0f}°)"
            print(f"  Run {run_name} gas→κ offset ({cluster}): obs={obs_mag:.1f}\" mod={mod_mag:.1f}\" direction={direction_str}")

        # Two-lobed check
        n_significant = len([p for p in peaks if p["val"] > 0.3 * peaks[0]["val"]])
        run["two_lobed"] = n_significant >= 2
        print(f"  Run {run_name} two-lobed: {'yes' if run['two_lobed'] else 'no'} ({n_significant} significant peaks)")

    # ── Step 4d: 1D merger-axis profiles ─────────────────
    print("\n  Extracting 1D merger-axis profiles...")
    gas_main_col, gas_main_row = ref_pixels["gas_main"]
    gas_sub_col,  gas_sub_row  = ref_pixels["gas_sub"]

    prof_broad  = extract_1d_profile(broad,   gas_main_col, gas_main_row, gas_sub_col, gas_sub_row)
    prof_A      = extract_1d_profile(kappa_A, gas_main_col, gas_main_row, gas_sub_col, gas_sub_row)
    prof_B      = extract_1d_profile(kappa_B, gas_main_col, gas_main_row, gas_sub_col, gas_sub_row)

    def norm01(arr):
        mn, mx = arr.min(), arr.max()
        return (arr - mn) / (mx - mn) if mx > mn else arr * 0

    prof_broad_n = norm01(prof_broad)
    prof_A_n     = norm01(prof_A)
    prof_B_n     = norm01(prof_B)

    metrics["profiles"] = {
        "broad": prof_broad_n.tolist(),
        "A": prof_A_n.tolist(),
        "B": prof_B_n.tolist(),
    }

    with open(CKP_METRICS, "wb") as f:
        pickle.dump(metrics, f)
    print(f"  Checkpoint saved: {CKP_METRICS}")

    # ── Step 5: Final comparison figure ──────────────────
    print("\n=== Step 5: Final comparison figure ===")

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.suptitle(
        "Bullet Cluster — Phase 3: Final Comparison with Observed References",
        fontsize=13, fontweight="bold", y=0.99,
    )

    marker_specs = [
        ("kappa_obs_main", "b", "*", 120, "Obs κ main"),
        ("kappa_obs_sub",  "b", "*", 120, "Obs κ sub"),
        ("gas_main",       "r", "x", 100, "Gas main"),
        ("gas_sub",        "r", "x", 100, "Gas sub"),
        ("gal_main_CD",    "lime", "D", 60, "CD galaxy"),
        ("gal_sub_BCG",    "lime", "D", 60, "BCG"),
    ]

    def overlay_markers(ax):
        handles = []
        for key, color, marker, size, lbl in marker_specs:
            c, r = ref_pixels[key]
            h = ax.scatter([c], [r], c=color, marker=marker, s=size,
                           edgecolors="white", linewidths=0.5, zorder=10, label=lbl)
            handles.append(h)
        return handles

    # Panel 1: broadband
    log_broad = safe_log(broad)
    vmin, vmax = np.nanpercentile(log_broad, [2, 98])
    im0 = axes[0, 0].imshow(log_broad, origin="lower", aspect="equal",
                              cmap="inferno", vmin=vmin, vmax=vmax)
    plt.colorbar(im0, ax=axes[0, 0], fraction=0.046, pad=0.04)
    axes[0, 0].set_title("X-ray Gas (ρ) — log₁₀ broadband", fontsize=10)
    handles = overlay_markers(axes[0, 0])

    # Panel 2: κ_model_A
    vmin_k, vmax_k = np.nanpercentile(kappa_A, [1, 99])
    im1 = axes[0, 1].imshow(kappa_A, origin="lower", aspect="equal",
                              cmap="hot", vmin=vmin_k, vmax=vmax_k)
    plt.colorbar(im1, ax=axes[0, 1], fraction=0.046, pad=0.04)
    axes[0, 1].set_title("κ_model_A — Run A (unweighted)", fontsize=10)
    overlay_markers(axes[0, 1])

    # Panel 3: κ_model_B
    vmin_k2, vmax_k2 = np.nanpercentile(kappa_B, [1, 99])
    im2 = axes[1, 0].imshow(kappa_B, origin="lower", aspect="equal",
                              cmap="hot", vmin=vmin_k2, vmax=vmax_k2)
    plt.colorbar(im2, ax=axes[1, 0], fraction=0.046, pad=0.04)
    axes[1, 0].set_title("κ_model_B — Run B (weighted)", fontsize=10)
    overlay_markers(axes[1, 0])

    # Panel 4: 1D profiles
    ax3 = axes[1, 1]
    x_axis = np.linspace(0, 1, len(prof_broad_n))
    ax3.plot(x_axis, prof_broad_n, "r-",  linewidth=2, label="X-ray (ρ)")
    ax3.plot(x_axis, prof_A_n,     "b--", linewidth=2, label="κ_model_A (Run A)")
    ax3.plot(x_axis, prof_B_n,     "g-.", linewidth=2, label="κ_model_B (Run B)")
    ax3.set_xlabel("Position along merger axis (gas_main → gas_sub)", fontsize=9)
    ax3.set_ylabel("Normalised intensity", fontsize=9)
    ax3.set_title("1D Profiles Along Merger Axis", fontsize=10)
    ax3.legend(fontsize=8)
    ax3.set_xlim(0, 1)
    ax3.set_ylim(-0.05, 1.05)
    ax3.grid(True, alpha=0.3)

    fig.legend(handles, [h.get_label() for h in handles],
               loc="lower center", ncol=6, fontsize=7, frameon=True,
               bbox_to_anchor=(0.5, 0.01))

    for ax in [axes[0, 0], axes[0, 1], axes[1, 0]]:
        ax.set_xlabel("x (binned px)", fontsize=8)
        ax.set_ylabel("y (binned px)", fontsize=8)
        scale_txt = f"1 px = {PIXEL_SCALE_ARCSEC:.1f}\""
        ax.text(0.02, 0.02, scale_txt, transform=ax.transAxes,
                fontsize=7, color="white", va="bottom",
                bbox=dict(boxstyle="round,pad=0.2", fc="black", alpha=0.6))

    plt.tight_layout(rect=[0, 0.04, 1, 0.97])
    plt.savefig(FIG_FINAL, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved {FIG_FINAL}")

    # ── Step 6: Summary table ────────────────────────────
    print("\n=== Step 6: Summary Statistics ===\n")

    def get_m(run_key, field, default="N/A"):
        return metrics.get(f"run_{run_key}", {}).get(field, default)

    run_a = metrics.get("run_A", {})
    run_b = metrics.get("run_B", {})

    pa = run_a["peaks"][0] if run_a.get("peaks") else {}
    pb = run_b["peaks"][0] if run_b.get("peaks") else {}

    rows = [
        ("Primary peak RA, DEC",
         f"({pa.get('ra', 0):.4f}, {pa.get('dec', 0):.4f})" if pa else "—",
         f"({pb.get('ra', 0):.4f}, {pb.get('dec', 0):.4f})" if pb else "—",
         "—"),
        ("Offset from obs κ main (arcsec)",
         f"{run_a.get('offset_kappa_obs_main', 0):.1f}\"",
         f"{run_b.get('offset_kappa_obs_main', 0):.1f}\"",
         "0\""),
        ("Offset from obs κ sub (arcsec)",
         f"{run_a.get('offset_kappa_obs_sub', 0):.1f}\"",
         f"{run_b.get('offset_kappa_obs_sub', 0):.1f}\"",
         "0\""),
        ("Offset from gas main (arcsec)",
         f"{run_a.get('offset_gas_main', 0):.1f}\"",
         f"{run_b.get('offset_gas_main', 0):.1f}\"",
         "~25\""),
        ("Offset from gas sub (arcsec)",
         f"{run_a.get('offset_gas_sub', 0):.1f}\"",
         f"{run_b.get('offset_gas_sub', 0):.1f}\"",
         "~50\""),
        ("Peak nearest feature",
         f"{run_a.get('nearest_feature', '—')} ({run_a.get('nearest_dist', 0):.0f}\")",
         f"{run_b.get('nearest_feature', '—')} ({run_b.get('nearest_dist', 0):.0f}\")",
         "galaxies"),
        ("Two-lobed structure?",
         "yes" if run_a.get("two_lobed") else "no",
         "yes" if run_b.get("two_lobed") else "no",
         "yes"),
    ]

    header = f"  {'Metric':<42s} | {'Run A (unwtd)':>24s} | {'Run B (wtd)':>24s} | {'Observed':>12s}"
    sep = "  " + "-" * (42 + 24 + 24 + 12 + 9)
    print(header)
    print(sep)
    for metric, a_val, b_val, obs in rows:
        print(f"  {metric:<42s} | {a_val:>24s} | {b_val:>24s} | {obs:>12s}")
    print(sep)

    # Gas-lensing offset direction
    print("\n  Gas→κ offset direction reproduction:")
    for run_name in ["A", "B"]:
        run = metrics.get(f"run_{run_name}", {})
        for cluster in ["main", "sub"]:
            info = run.get(f"gas_lensing_offset_{cluster}", {})
            if info:
                direction = "SAME" if info["same_direction"] else f"DIFFERENT ({info['angle_diff']:.0f}°)"
                print(f"    Run {run_name} ({cluster}): obs={info['obs_offset']:.1f}\" mod={info['mod_offset']:.1f}\" dir={direction}")

    print(f"\n  Figure: {FIG_FINAL}")
    print("=" * 60)
    print("  Phase 3 pipeline completed successfully.")


if __name__ == "__main__":
    main()
