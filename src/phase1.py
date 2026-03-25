"""
Lensing EXP1.0 — Phase 1 Pipeline
Chandra Data Download, Band Images, and Hardness Ratio Verification
Target: Bullet Cluster (1E 0657-56), ObsID 4986
"""

import os
import sys
import pickle
import warnings
import urllib.request
import urllib.error
import gzip
import shutil

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

from scipy.ndimage import gaussian_filter, sobel
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")

# ──────────────────────────────────────────────────────────────
# Paths
# ──────────────────────────────────────────────────────────────
DATA_DIR        = "data"
CHECKPOINT_DIR  = "checkpoints"
OUTPUT_DIR      = "outputs"

EVT2_PATH       = os.path.join(DATA_DIR, "evt2.fits")
EVT2_GZ_PATH    = EVT2_PATH + ".gz"

BROAD_FITS      = os.path.join(DATA_DIR, "broadband.fits")
SOFT_FITS       = os.path.join(DATA_DIR, "soft.fits")
HARD_FITS       = os.path.join(DATA_DIR, "hard.fits")
HR_FITS         = os.path.join(DATA_DIR, "hardness_ratio.fits")
DIAG_PNG        = "phase1_diagnostic.png"

CKP_EVT2        = os.path.join(CHECKPOINT_DIR, "evt2_raw.pkl")
CKP_BANDS       = os.path.join(CHECKPOINT_DIR, "band_images.pkl")
CKP_HR          = os.path.join(CHECKPOINT_DIR, "hardness_ratio.pkl")

for d in [DATA_DIR, CHECKPOINT_DIR, OUTPUT_DIR]:
    os.makedirs(d, exist_ok=True)

# ──────────────────────────────────────────────────────────────
# Energy bands (eV)
# ──────────────────────────────────────────────────────────────
BAND_BROAD = (800,  4000)
BAND_SOFT  = (500,  2000)
BAND_HARD  = (2000, 8000)

BIN_SIZE   = 4   # pixels (≈2 arcsec per output pixel)
SMOOTH_SIG = 2   # Gaussian sigma for HR smoothing
MIN_SOFT   = 5   # minimum soft counts to include in HR

# ──────────────────────────────────────────────────────────────
# Step 1: Download evt2.fits
# ──────────────────────────────────────────────────────────────

# Known candidate URLs for ObsID 4986 evt2 file
CANDIDATE_URLS = [
    # CDA FTP primary archive paths (ACIS-I, various version suffixes)
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N004_evt2.fits.gz",
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N003_evt2.fits.gz",
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N002_evt2.fits.gz",
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N001_evt2.fits.gz",
    # Uncompressed variants
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N004_evt2.fits",
    "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/acisf04986N003_evt2.fits",
]


def download_with_progress(url, dest):
    """Download url → dest with a progress bar."""
    print(f"  Trying: {url}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "ChandraLensingPipeline/1.0"})
        with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as fout:
            total = resp.headers.get("Content-Length")
            total = int(total) if total else None
            downloaded = 0
            chunk = 1 << 16
            while True:
                block = resp.read(chunk)
                if not block:
                    break
                fout.write(block)
                downloaded += len(block)
                if total:
                    pct = 100 * downloaded / total
                    sys.stdout.write(f"\r    {downloaded/1e6:.1f}/{total/1e6:.1f} MB ({pct:.0f}%)")
                    sys.stdout.flush()
            print()
        return True
    except Exception as e:
        print(f"  Failed: {e}")
        if os.path.exists(dest):
            os.remove(dest)
        return False


def discover_and_download_evt2():
    """Try to find and download the evt2 file for ObsID 4986."""
    print("\n=== Step 1: Downloading evt2.fits for ObsID 4986 ===")

    if os.path.exists(EVT2_PATH) and os.path.getsize(EVT2_PATH) > 1e6:
        print(f"  Already have {EVT2_PATH} ({os.path.getsize(EVT2_PATH)/1e6:.1f} MB)")
        return True

    # First try to list the directory to find the correct filename
    index_url = "https://cxc.cfa.harvard.edu/cdaftp/byobsid/6/4986/primary/"
    print(f"  Browsing archive directory: {index_url}")
    try:
        req = urllib.request.Request(index_url, headers={"User-Agent": "ChandraLensingPipeline/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            content = resp.read().decode("utf-8", errors="replace")
        # Parse filenames from directory listing
        import re
        filenames = re.findall(r'href="([^"]*evt2[^"]*\.fits(?:\.gz)?)"', content, re.IGNORECASE)
        if filenames:
            print(f"  Found evt2 files: {filenames}")
            for fname in filenames:
                url = index_url + fname.lstrip("/")
                dest = EVT2_GZ_PATH if fname.endswith(".gz") else EVT2_PATH
                if download_with_progress(url, dest):
                    if dest == EVT2_GZ_PATH:
                        return decompress_gz()
                    return True
    except Exception as e:
        print(f"  Directory listing failed: {e}")

    # Fall back to candidate URL list
    for url in CANDIDATE_URLS:
        dest = EVT2_GZ_PATH if url.endswith(".gz") else EVT2_PATH
        if download_with_progress(url, dest):
            if dest == EVT2_GZ_PATH:
                return decompress_gz()
            return True

    print("\n  ERROR: Could not download evt2.fits automatically.")
    print("  Please download ObsID 4986 manually from:")
    print("  https://cda.harvard.edu/chaser/  (search target: 1E 0657-56)")
    print(f"  and place the evt2.fits file at: {os.path.abspath(EVT2_PATH)}")
    return False


def decompress_gz():
    """Decompress EVT2_GZ_PATH → EVT2_PATH."""
    print(f"  Decompressing {EVT2_GZ_PATH} ...")
    with gzip.open(EVT2_GZ_PATH, "rb") as f_in, open(EVT2_PATH, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)
    os.remove(EVT2_GZ_PATH)
    print(f"  Decompressed → {EVT2_PATH} ({os.path.getsize(EVT2_PATH)/1e6:.1f} MB)")
    return True


# ──────────────────────────────────────────────────────────────
# Step 2: Inspect event file
# ──────────────────────────────────────────────────────────────

def inspect_evt2(hdul):
    """Print metadata and return (events_hdu, header)."""
    print("\n=== Step 2: Inspecting event file ===")
    print("\nHDU list:")
    hdul.info()

    # Find EVENTS extension
    evt_hdu = None
    for h in hdul:
        if h.name in ("EVENTS", "EVENTS "):
            evt_hdu = h
            break
    if evt_hdu is None and len(hdul) > 1:
        evt_hdu = hdul[1]

    hdr = evt_hdu.header
    cols = [c.name.lower() for c in evt_hdu.columns]
    print(f"\nColumns in EVENTS: {cols}")

    for required in ("x", "y", "energy", "time"):
        status = "✓" if required in cols else "✗ MISSING"
        print(f"  {required}: {status}")

    data = evt_hdu.data
    energy = data["energy"]
    total_counts = len(data)
    e_min, e_max = float(energy.min()), float(energy.max())

    ra_nom  = hdr.get("RA_NOM",  hdr.get("RA_TARG",  "N/A"))
    dec_nom = hdr.get("DEC_NOM", hdr.get("DEC_TARG", "N/A"))

    print(f"\nPointing: RA_NOM={ra_nom}, DEC_NOM={dec_nom}")
    print(f"Total events: {total_counts:,}")
    print(f"Energy range: {e_min:.0f} – {e_max:.0f} eV")

    # WCS info
    try:
        wcs = WCS(hdr, naxis=2)
        print(f"\nWCS (2-axis): {wcs}")
    except Exception as e:
        print(f"  WCS: {e}")

    meta = dict(
        total_counts=total_counts,
        energy_min=e_min,
        energy_max=e_max,
        ra_nom=ra_nom,
        dec_nom=dec_nom,
        columns=cols,
    )
    return evt_hdu, meta


# ──────────────────────────────────────────────────────────────
# Step 3: Create band images
# ──────────────────────────────────────────────────────────────

def make_band_image(data, emin, emax, x_col, y_col, x_range, y_range, bin_size):
    """Bin events in [emin, emax] eV into a 2D image."""
    mask = (data["energy"] >= emin) & (data["energy"] <= emax)
    xx = data[x_col][mask]
    yy = data[y_col][mask]

    x0, x1 = x_range
    y0, y1 = y_range
    nx = int((x1 - x0) / bin_size) + 1
    ny = int((y1 - y0) / bin_size) + 1

    img, _, _ = np.histogram2d(
        xx, yy,
        bins=[nx, ny],
        range=[[x0, x1], [y0, y1]],
    )
    return img.T  # (ny, nx) — row = y, col = x


def save_band_fits(img, path, header_comment="Band image"):
    """Save a 2D numpy array as a FITS file."""
    hdu = fits.PrimaryHDU(img.astype(np.float32))
    hdu.header["COMMENT"] = header_comment
    hdu.writeto(path, overwrite=True)
    print(f"  Saved {path}  shape={img.shape}  sum={img.sum():.0f}")


def create_band_images(evt_hdu):
    """Create broadband, soft, and hard images."""
    print("\n=== Step 3: Creating band images ===")
    data = evt_hdu.data

    # Determine coordinate columns (some obs use x/y, some X/Y)
    cols_lower = [c.name.lower() for c in evt_hdu.columns]
    x_col = "x" if "x" in cols_lower else "X"
    y_col = "y" if "y" in cols_lower else "Y"
    # Match case to actual column names
    actual_cols = [c.name for c in evt_hdu.columns]
    x_col = next(c for c in actual_cols if c.lower() == "x")
    y_col = next(c for c in actual_cols if c.lower() == "y")

    xx = data[x_col]
    yy = data[y_col]
    x_range = (float(xx.min()), float(xx.max()))
    y_range = (float(yy.min()), float(yy.max()))
    print(f"  Sky x range: {x_range[0]:.0f} – {x_range[1]:.0f}")
    print(f"  Sky y range: {y_range[0]:.0f} – {y_range[1]:.0f}")

    broad = make_band_image(data, *BAND_BROAD, x_col, y_col, x_range, y_range, BIN_SIZE)
    soft  = make_band_image(data, *BAND_SOFT,  x_col, y_col, x_range, y_range, BIN_SIZE)
    hard  = make_band_image(data, *BAND_HARD,  x_col, y_col, x_range, y_range, BIN_SIZE)

    save_band_fits(broad, BROAD_FITS, f"Broadband {BAND_BROAD[0]}-{BAND_BROAD[1]} eV")
    save_band_fits(soft,  SOFT_FITS,  f"Soft {BAND_SOFT[0]}-{BAND_SOFT[1]} eV")
    save_band_fits(hard,  HARD_FITS,  f"Hard {BAND_HARD[0]}-{BAND_HARD[1]} eV")

    return broad, soft, hard, x_range, y_range


# ──────────────────────────────────────────────────────────────
# Step 4: Hardness ratio map
# ──────────────────────────────────────────────────────────────

def compute_hardness_ratio(soft, hard):
    """Compute T_proxy = hard/soft, mask noisy pixels, smooth."""
    print("\n=== Step 4: Computing hardness ratio ===")

    hr = np.full(soft.shape, np.nan, dtype=np.float32)
    valid = soft >= MIN_SOFT
    hr[valid] = hard[valid].astype(np.float64) / soft[valid].astype(np.float64)

    n_valid = valid.sum()
    n_total = valid.size
    print(f"  Valid pixels (soft >= {MIN_SOFT}): {n_valid:,} / {n_total:,} ({100*n_valid/n_total:.1f}%)")
    print(f"  HR range (before smooth): {np.nanmin(hr):.3f} – {np.nanmax(hr):.3f}")

    # Gaussian smooth — fill NaNs with 0 for convolution, then restore mask
    hr_filled = np.where(np.isnan(hr), 0.0, hr)
    weight    = np.where(np.isnan(hr), 0.0, 1.0)
    hr_sm_num = gaussian_filter(hr_filled, sigma=SMOOTH_SIG)
    hr_sm_den = gaussian_filter(weight,    sigma=SMOOTH_SIG)
    hr_smooth = np.where(hr_sm_den > 0.1, hr_sm_num / hr_sm_den, np.nan)

    print(f"  HR range (after smooth):  {np.nanmin(hr_smooth):.3f} – {np.nanmax(hr_smooth):.3f}")

    hdu = fits.PrimaryHDU(hr_smooth)
    hdu.header["COMMENT"] = "Hardness ratio (hard/soft), smoothed"
    hdu.writeto(HR_FITS, overwrite=True)
    print(f"  Saved {HR_FITS}")

    return hr_smooth


# ──────────────────────────────────────────────────────────────
# Step 5: Verify gradients
# ──────────────────────────────────────────────────────────────

def verify_gradients(broad, hr_smooth):
    """Compute gradient magnitudes; verify HR gradient is non-trivial."""
    print("\n=== Step 5: Verifying gradients ===")

    # Broadband gradient
    gy_b, gx_b = np.gradient(broad.astype(np.float64))
    grad_broad = np.sqrt(gx_b**2 + gy_b**2)

    # HR gradient (work on valid pixels only)
    hr_filled = np.where(np.isnan(hr_smooth), 0.0, hr_smooth)
    gy_h, gx_h = np.gradient(hr_filled)
    grad_hr = np.sqrt(gx_h**2 + gy_h**2)
    # Mask where HR itself is NaN
    grad_hr[np.isnan(hr_smooth)] = np.nan

    # Statistics
    gb_max  = np.nanmax(grad_broad)
    gb_mean = np.nanmean(grad_broad)
    gh_max  = np.nanmax(grad_hr)
    gh_mean = np.nanmean(grad_hr)
    gh_std  = np.nanstd(grad_hr)

    print(f"  |∇ρ|  max={gb_max:.2f}  mean={gb_mean:.4f}")
    print(f"  |∇T_proxy|  max={gh_max:.4f}  mean={gh_mean:.4f}  std={gh_std:.4f}")

    # Verdict: coefficient of variation > 0.1 ⟹ meaningful structure
    if gh_mean > 0 and gh_std / gh_mean > 0.1:
        verdict = True
        print("  ✓ |∇T_proxy| shows meaningful spatial structure (CV > 10%)")
    elif gh_max > 0 and gh_max / (gh_mean + 1e-12) > 2.0:
        verdict = True
        print("  ✓ |∇T_proxy| shows localized peaks (max/mean > 2)")
    else:
        verdict = False
        print("  ✗ WARNING: |∇T_proxy| appears nearly uniform — HR proxy may have failed")

    return grad_broad, grad_hr, verdict


# ──────────────────────────────────────────────────────────────
# Step 6: Diagnostic plot
# ──────────────────────────────────────────────────────────────

def safe_log(img):
    """Log-scale image, replacing zeros/negatives with NaN."""
    out = np.where(img > 0, np.log10(img.astype(np.float64)), np.nan)
    return out


def plot_diagnostics(broad, soft, hard, hr_smooth, grad_broad, grad_hr):
    print("\n=== Step 6: Producing diagnostic plot ===")

    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    fig.suptitle(
        "Bullet Cluster (1E 0657-56) — Chandra ObsID 4986 — Phase 1 Diagnostics",
        fontsize=14, fontweight="bold", y=0.98
    )

    panels = [
        (axes[0, 0], safe_log(broad),   "Broadband (0.8–4.0 keV)\nlog₁₀ counts", "inferno",   False),
        (axes[0, 1], safe_log(soft),    "Soft band (0.5–2.0 keV)\nlog₁₀ counts", "inferno",   False),
        (axes[0, 2], safe_log(hard),    "Hard band (2.0–8.0 keV)\nlog₁₀ counts", "inferno",   False),
        (axes[1, 0], hr_smooth,         "Hardness Ratio\nhard/soft (smoothed σ=2)", "RdYlBu_r", True),
        (axes[1, 1], grad_broad,        "|∇ρ|  broadband gradient",               "viridis",   False),
        (axes[1, 2], grad_hr,           "|∇T_proxy|  HR gradient",                "plasma",    False),
    ]

    for ax, data, title, cmap, is_hr in panels:
        if data is None:
            ax.set_visible(False)
            continue
        valid = data[~np.isnan(data)]
        if len(valid) == 0:
            ax.text(0.5, 0.5, "No data", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(title, fontsize=10)
            continue

        vmin, vmax = np.nanpercentile(data, [2, 98])
        if is_hr:
            # Symmetric around median for diverging map
            med = np.nanmedian(data)
            span = max(abs(vmax - med), abs(med - vmin))
            vmin, vmax = med - span, med + span

        im = ax.imshow(
            data,
            origin="lower",
            aspect="equal",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            interpolation="nearest",
        )
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        ax.set_title(title, fontsize=10, pad=6)
        ax.set_xlabel("x (binned pixels)")
        ax.set_ylabel("y (binned pixels)")

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(DIAG_PNG, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved {DIAG_PNG}")


# ──────────────────────────────────────────────────────────────
# Main
# ──────────────────────────────────────────────────────────────

def main():
    print("=" * 60)
    print("  Lensing EXP1.0 — Phase 1 Pipeline")
    print("  Bullet Cluster (1E 0657-56) | ObsID 4986")
    print("=" * 60)

    # Step 1 — Download
    ok = discover_and_download_evt2()
    if not ok:
        sys.exit(1)

    # Step 2 — Inspect
    print(f"\n  Opening {EVT2_PATH} ...")
    hdul = fits.open(EVT2_PATH, memmap=True)
    evt_hdu, meta = inspect_evt2(hdul)

    # Checkpoint evt2 metadata
    with open(CKP_EVT2, "wb") as f:
        pickle.dump(meta, f)
    print(f"  Checkpoint saved: {CKP_EVT2}")

    # Step 3 — Band images
    broad, soft, hard, x_range, y_range = create_band_images(evt_hdu)

    # Checkpoint band images
    band_ck = dict(
        broad=broad, soft=soft, hard=hard,
        x_range=x_range, y_range=y_range,
    )
    with open(CKP_BANDS, "wb") as f:
        pickle.dump(band_ck, f)
    print(f"  Checkpoint saved: {CKP_BANDS}")

    # Step 4 — Hardness ratio
    hr_smooth = compute_hardness_ratio(soft, hard)

    with open(CKP_HR, "wb") as f:
        pickle.dump({"hr_smooth": hr_smooth}, f)
    print(f"  Checkpoint saved: {CKP_HR}")

    # Step 5 — Verify gradients
    grad_broad, grad_hr, verdict = verify_gradients(broad, hr_smooth)

    # Step 6 — Diagnostic plot
    plot_diagnostics(broad, soft, hard, hr_smooth, grad_broad, grad_hr)

    hdul.close()

    # ── Summary ──────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("  PHASE 1 SUMMARY")
    print("=" * 60)
    print(f"  Pointing:      RA={meta['ra_nom']}, DEC={meta['dec_nom']}")
    print(f"  Total events:  {meta['total_counts']:,}")
    print(f"  Energy range:  {meta['energy_min']:.0f} – {meta['energy_max']:.0f} eV")
    print(f"  Broadband image shape: {broad.shape}  total counts: {broad.sum():.0f}")
    print(f"  Soft image:    {soft.sum():.0f} counts")
    print(f"  Hard image:    {hard.sum():.0f} counts")
    print(f"  |∇T_proxy| spatial structure: {'YES ✓' if verdict else 'NO ✗ — FALLBACK NEEDED'}")
    print(f"  Diagnostic plot: {os.path.abspath(DIAG_PNG)}")
    print("=" * 60)

    if not verdict:
        print("\n  STOP: |∇T_proxy| is essentially flat.")
        print("  The hardness ratio proxy has FAILED at this pixel scale.")
        print("  A fallback temperature proxy is required.")
        sys.exit(2)

    print("\n  Phase 1 completed successfully.")
    return True


def run_phase(script, label):
    """Run a phase pipeline as a subprocess."""
    import subprocess
    print(f"\n  Launching {label}...")
    result = subprocess.run([sys.executable, script], capture_output=False)
    return result.returncode == 0


if __name__ == "__main__":
    success = main()
    if success:
        if run_phase("pipeline_phase2.py", "Phase 2"):
            if run_phase("pipeline_phase3.py", "Phase 3"):
                run_phase("pipeline_phase4.py", "Phase 4 (Forensic Addendum)")
