"""
Lensing EXP1.0 — Phase 2 Pipeline
Transition Field, Galaxy Mask, Run A and Run B kappa_model Maps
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

from scipy.ndimage import gaussian_filter
from astropy.io import fits

warnings.filterwarnings("ignore")

DATA_DIR       = "data"
CHECKPOINT_DIR = "checkpoints"
RESULTS_DIR    = "results"

for d in [DATA_DIR, CHECKPOINT_DIR, RESULTS_DIR]:
    os.makedirs(d, exist_ok=True)

BROAD_FITS = os.path.join(DATA_DIR, "broadband.fits")
HR_FITS    = os.path.join(DATA_DIR, "hardness_ratio.fits")
EVT2_PATH  = os.path.join(DATA_DIR, "evt2.fits")

KAPPA_A_FITS = os.path.join(RESULTS_DIR, "kappa_model_A.fits")
KAPPA_B_FITS = os.path.join(RESULTS_DIR, "kappa_model_B.fits")

CKP_GRADS  = os.path.join(CHECKPOINT_DIR, "gradients.pkl")
CKP_CHI    = os.path.join(CHECKPOINT_DIR, "chi_map.pkl")
CKP_KAPPA  = os.path.join(CHECKPOINT_DIR, "kappa_models.pkl")

CKP_BANDS  = os.path.join(CHECKPOINT_DIR, "band_images.pkl")

FIG_CONSTRUCTION = os.path.join(RESULTS_DIR, "phase2_construction.png")
FIG_COMPARISON   = os.path.join(RESULTS_DIR, "phase2_comparison.png")

BIN_SIZE = 4

# Galaxy centroids (RA, DEC in degrees) from the literature
MAIN_CLUSTER_RA,  MAIN_CLUSTER_DEC  = 104.62, -55.95
SUBCLUSTER_RA,    SUBCLUSTER_DEC    = 104.57, -55.94

GALAXY_RADIUS_ARCSEC = 60.0
CHI_GALAXY     = 0.7
CHI_BACKGROUND = 0.05
CHI_SMOOTH_SIG = 5
GRAD_SMOOTH_SIG = 1


def safe_log(img):
    return np.where(img > 0, np.log10(img.astype(np.float64)), np.nan)


def load_phase1():
    """Load broadband + hardness ratio from FITS and confirm same grid."""
    print("\n=== Step 1: Loading Phase 1 products ===")

    broad = fits.getdata(BROAD_FITS).astype(np.float64)
    hr    = fits.getdata(HR_FITS).astype(np.float64)

    print(f"  Broadband shape: {broad.shape}   sum: {broad.sum():.0f}")
    print(f"  HR shape:        {hr.shape}")

    if broad.shape != hr.shape:
        print("  ERROR: broadband and HR shapes do not match!")
        sys.exit(1)
    print("  Shapes match ✓")

    return broad, hr


def get_sky_ranges():
    """Retrieve the sky coordinate ranges from the band_images checkpoint."""
    with open(CKP_BANDS, "rb") as f:
        ck = pickle.load(f)
    return ck["x_range"], ck["y_range"]


def radec_to_pixel(ra, dec, evt2_path, x_range, y_range, img_shape):
    """Convert RA/DEC to pixel position in the binned image.

    Uses the event file header WCS table keywords (TCRVLn, TCRPXn, TCDLTn)
    for the x and y sky columns.
    """
    hdr = fits.getheader(evt2_path, ext=1)

    # Find which column numbers correspond to 'x' and 'y'
    x_col = y_col = None
    for i in range(1, 30):
        ttype = hdr.get(f"TTYPE{i}", "").strip().lower()
        if ttype == "x":
            x_col = i
        elif ttype == "y":
            y_col = i

    if x_col is None or y_col is None:
        print("  WARNING: could not find x/y column WCS in evt2 header")
        print("  Falling back to image-center estimate")
        return None, None

    # Sky pixel WCS
    crval_x = hdr.get(f"TCRVL{x_col}", 0.0)
    crpix_x = hdr.get(f"TCRPX{x_col}", 0.0)
    cdelt_x = hdr.get(f"TCDLT{x_col}", 1.0)

    crval_y = hdr.get(f"TCRVL{y_col}", 0.0)
    crpix_y = hdr.get(f"TCRPX{y_col}", 0.0)
    cdelt_y = hdr.get(f"TCDLT{y_col}", 1.0)

    print(f"  Sky WCS x: CRVAL={crval_x}, CRPIX={crpix_x}, CDELT={cdelt_x}")
    print(f"  Sky WCS y: CRVAL={crval_y}, CRPIX={crpix_y}, CDELT={cdelt_y}")

    # RA/DEC → sky pixel (tangent projection, small-angle approx)
    cos_dec = np.cos(np.radians(dec))
    delta_ra  = (ra - crval_x) * cos_dec  # degrees on sky
    delta_dec = (dec - crval_y)

    sky_x = crpix_x + delta_ra  / cdelt_x
    sky_y = crpix_y + delta_dec / cdelt_y

    # sky pixel → binned image pixel
    x0, x1 = x_range
    y0, y1 = y_range
    img_px = (sky_x - x0) / BIN_SIZE
    img_py = (sky_y - y0) / BIN_SIZE

    print(f"  RA={ra:.4f} DEC={dec:.4f} → sky=({sky_x:.1f}, {sky_y:.1f}) → img=({img_px:.1f}, {img_py:.1f})")
    return img_px, img_py


def compute_gradients(broad, hr):
    """Compute |∇ρ| and |∇T|, smooth, return both."""
    print("\n=== Step 2: Computing gradients ===")

    # Broadband gradient
    gy_b, gx_b = np.gradient(broad)
    grad_rho_raw = np.sqrt(gx_b**2 + gy_b**2)
    grad_rho = gaussian_filter(grad_rho_raw, sigma=GRAD_SMOOTH_SIG)

    # HR gradient (fill NaN with 0 before gradient)
    hr_filled = np.where(np.isnan(hr), 0.0, hr)
    gy_h, gx_h = np.gradient(hr_filled)
    grad_T_raw = np.sqrt(gx_h**2 + gy_h**2)
    grad_T = gaussian_filter(grad_T_raw, sigma=GRAD_SMOOTH_SIG)

    print(f"  |∇ρ|  max={grad_rho.max():.4f}  mean={grad_rho.mean():.4f}")
    print(f"  |∇T|  max={grad_T.max():.4f}   mean={grad_T.mean():.4f}")

    return grad_rho, grad_T


def construct_transition_field(grad_rho, grad_T):
    """Z_trans = |∇ρ| * |∇T|, normalised to [0,1]."""
    print("\n=== Step 3: Constructing transition field ===")

    Z_trans = grad_rho * grad_T
    Z_max = Z_trans.max()
    Z_trans_norm = Z_trans / Z_max if Z_max > 0 else Z_trans

    print(f"  Z_trans max (raw):  {Z_max:.6f}")
    print(f"  Z_trans_norm range: {Z_trans_norm.min():.6f} – {Z_trans_norm.max():.6f}")
    print(f"  Z_trans_norm mean:  {Z_trans_norm.mean():.6f}")
    print(f"  Z_trans_norm > 0.1: {(Z_trans_norm > 0.1).sum():,} pixels")
    print(f"  Z_trans_norm > 0.5: {(Z_trans_norm > 0.5).sum():,} pixels")

    return Z_trans_norm


def run_a(Z_trans_norm):
    """Run A: kappa_model_A = Z_trans_norm (unweighted)."""
    print("\n=== Step 4: Run A — Unweighted κ_model ===")

    kappa_A = Z_trans_norm.copy()

    hdu = fits.PrimaryHDU(kappa_A.astype(np.float32))
    hdu.header["COMMENT"] = "kappa_model_A: unweighted transition field"
    hdu.writeto(KAPPA_A_FITS, overwrite=True)
    print(f"  Saved {KAPPA_A_FITS}")

    return kappa_A


def build_galaxy_mask(img_shape, x_range, y_range):
    """Build χ(x,y) coherence weight map with galaxy apertures."""
    print("\n=== Step 5: Building galaxy mask for Run B ===")

    ny, nx = img_shape
    chi = np.full((ny, nx), CHI_BACKGROUND, dtype=np.float64)

    # Convert galaxy centroids to image pixel coordinates
    centroids = [
        ("Main cluster", MAIN_CLUSTER_RA, MAIN_CLUSTER_DEC),
        ("Subcluster",   SUBCLUSTER_RA,   SUBCLUSTER_DEC),
    ]

    radius_pix = GALAXY_RADIUS_ARCSEC / (0.492 * BIN_SIZE)
    print(f"  Galaxy aperture radius: {GALAXY_RADIUS_ARCSEC}\" = {radius_pix:.1f} binned pixels")

    yy, xx = np.mgrid[0:ny, 0:nx]

    for name, ra, dec in centroids:
        px, py = radec_to_pixel(ra, dec, EVT2_PATH, x_range, y_range, img_shape)
        if px is None:
            continue
        dist = np.sqrt((xx - px)**2 + (yy - py)**2)
        within = dist <= radius_pix
        chi[within] = CHI_GALAXY
        n_pix = within.sum()
        print(f"  {name}: center=({px:.1f}, {py:.1f}), {n_pix:,} pixels set to χ={CHI_GALAXY}")

    # Smooth boundary
    chi = gaussian_filter(chi, sigma=CHI_SMOOTH_SIG)

    print(f"  χ map range: {chi.min():.4f} – {chi.max():.4f}")
    print(f"  χ map mean:  {chi.mean():.4f}")

    return chi


def run_b(Z_trans_norm, chi):
    """Run B: kappa_model_B = (Z_trans * chi) / max."""
    print("\n=== Step 6: Run B — Weighted κ_model ===")

    Psi = Z_trans_norm * chi
    Psi_max = Psi.max()
    kappa_B = Psi / Psi_max if Psi_max > 0 else Psi

    hdu = fits.PrimaryHDU(kappa_B.astype(np.float32))
    hdu.header["COMMENT"] = "kappa_model_B: chi-weighted transition field"
    hdu.writeto(KAPPA_B_FITS, overwrite=True)
    print(f"  Saved {KAPPA_B_FITS}")

    return kappa_B


def plot_construction(grad_rho, grad_T, Z_trans_norm, chi, kappa_A, kappa_B):
    """Figure 1: 2×3 construction diagnostic."""
    print("\n=== Step 7a: Construction diagnostic plot ===")

    fig, axes = plt.subplots(2, 3, figsize=(18, 11))
    fig.suptitle(
        "Bullet Cluster — Phase 2: Transition Field Construction",
        fontsize=14, fontweight="bold", y=0.98,
    )

    panels = [
        (axes[0, 0], grad_rho,      "|∇ρ| density gradient",                "viridis", False),
        (axes[0, 1], grad_T,        "|∇T| temperature gradient",            "plasma",  False),
        (axes[0, 2], Z_trans_norm,  "Z_trans (transition field)",           "inferno", False),
        (axes[1, 0], chi,           "χ weight map\n(galaxy apertures)",     "RdYlBu_r", True),
        (axes[1, 1], kappa_A,       "κ_model_A\n(Run A, unweighted)",      "hot",     False),
        (axes[1, 2], kappa_B,       "κ_model_B\n(Run B, weighted)",        "hot",     False),
    ]

    for ax, data, title, cmap, is_chi in panels:
        valid = data[~np.isnan(data)] if np.any(np.isnan(data)) else data.ravel()
        if len(valid) == 0:
            ax.set_visible(False)
            continue

        if is_chi:
            vmin, vmax = chi.min(), chi.max()
        else:
            vmin, vmax = np.percentile(valid, [1, 99])

        im = ax.imshow(data, origin="lower", aspect="equal", cmap=cmap,
                        vmin=vmin, vmax=vmax, interpolation="nearest")
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        ax.set_title(title, fontsize=10, pad=6)
        ax.set_xlabel("x (binned px)")
        ax.set_ylabel("y (binned px)")

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(FIG_CONSTRUCTION, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved {FIG_CONSTRUCTION}")


def plot_comparison(broad, kappa_A, kappa_B):
    """Figure 2: 1×3 direct comparison with X-ray contours overlaid."""
    print("\n=== Step 7b: Comparison plot ===")

    fig, axes = plt.subplots(1, 3, figsize=(21, 7))
    fig.suptitle(
        "Bullet Cluster — Run A vs Run B with X-ray Contours",
        fontsize=14, fontweight="bold", y=0.99,
    )

    log_broad = safe_log(broad)
    broad_smooth = gaussian_filter(np.nan_to_num(log_broad, nan=0.0), sigma=3)

    # Contour levels — 4 evenly spaced in the log-scale range
    bv = broad_smooth[broad_smooth > 0]
    if len(bv) > 0:
        c_min, c_max = np.percentile(bv, [30, 95])
        contour_levels = np.linspace(c_min, c_max, 4)
    else:
        contour_levels = None

    # Panel 1: X-ray gas
    vmin, vmax = np.nanpercentile(log_broad, [2, 98])
    im0 = axes[0].imshow(log_broad, origin="lower", aspect="equal",
                          cmap="inferno", vmin=vmin, vmax=vmax)
    plt.colorbar(im0, ax=axes[0], fraction=0.046, pad=0.04)
    axes[0].set_title("X-ray Gas (ρ)\nlog₁₀ broadband", fontsize=11)

    # Panel 2 & 3: kappa models with contour overlay
    for ax, kappa, label in [
        (axes[1], kappa_A, "Run A: Z_trans (unweighted)"),
        (axes[2], kappa_B, "Run B: Z_trans × χ (weighted)"),
    ]:
        vmin_k, vmax_k = np.nanpercentile(kappa, [1, 99])
        im = ax.imshow(kappa, origin="lower", aspect="equal",
                        cmap="hot", vmin=vmin_k, vmax=vmax_k)
        plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

        if contour_levels is not None:
            ax.contour(broad_smooth, levels=contour_levels,
                       colors="white", linewidths=0.7, alpha=0.8)

        ax.set_title(label, fontsize=11)

    for ax in axes:
        ax.set_xlabel("x (binned px)")
        ax.set_ylabel("y (binned px)")

    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.savefig(FIG_COMPARISON, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved {FIG_COMPARISON}")


def main():
    print("=" * 60)
    print("  Lensing EXP1.0 — Phase 2 Pipeline")
    print("  Transition Field + κ_model Maps")
    print("=" * 60)

    # Step 1 — Load
    broad, hr = load_phase1()
    x_range, y_range = get_sky_ranges()

    # Step 2 — Gradients
    grad_rho, grad_T = compute_gradients(broad, hr)

    # Step 3 — Transition field
    Z_trans_norm = construct_transition_field(grad_rho, grad_T)

    # Checkpoint gradients
    with open(CKP_GRADS, "wb") as f:
        pickle.dump({"grad_rho": grad_rho, "grad_T": grad_T, "Z_trans": Z_trans_norm}, f)
    print(f"  Checkpoint saved: {CKP_GRADS}")

    # Step 4 — Run A
    kappa_A = run_a(Z_trans_norm)

    # Step 5 — Galaxy mask
    chi = build_galaxy_mask(broad.shape, x_range, y_range)

    with open(CKP_CHI, "wb") as f:
        pickle.dump({"chi": chi}, f)
    print(f"  Checkpoint saved: {CKP_CHI}")

    # Step 6 — Run B
    kappa_B = run_b(Z_trans_norm, chi)

    # Checkpoint kappa models
    with open(CKP_KAPPA, "wb") as f:
        pickle.dump({"kappa_A": kappa_A, "kappa_B": kappa_B}, f)
    print(f"  Checkpoint saved: {CKP_KAPPA}")

    # Step 7 — Diagnostic plots
    plot_construction(grad_rho, grad_T, Z_trans_norm, chi, kappa_A, kappa_B)
    plot_comparison(broad, kappa_A, kappa_B)

    # ── Summary ──────────────────────────────────────────
    print("\n" + "=" * 60)
    print("  PHASE 2 SUMMARY")
    print("=" * 60)
    print(f"  Image shape:           {broad.shape}")
    print(f"  |∇ρ| max:              {grad_rho.max():.4f}")
    print(f"  |∇T| max:              {grad_T.max():.4f}")
    print(f"  Z_trans max (norm):    {Z_trans_norm.max():.6f}")
    print(f"  Z_trans mean:          {Z_trans_norm.mean():.6f}")
    print(f"  Z_trans > 0.1:         {(Z_trans_norm > 0.1).sum():,} px")
    print(f"  Z_trans > 0.5:         {(Z_trans_norm > 0.5).sum():,} px")
    print(f"  κ_model_A max:         {kappa_A.max():.6f}")
    print(f"  κ_model_B max:         {kappa_B.max():.6f}")
    print(f"  χ map range:           {chi.min():.4f} – {chi.max():.4f}")

    # Quick structural analysis
    peak_A = np.unravel_index(np.nanargmax(kappa_A), kappa_A.shape)
    peak_B = np.unravel_index(np.nanargmax(kappa_B), kappa_B.shape)
    broad_peak = np.unravel_index(np.nanargmax(broad), broad.shape)
    print(f"\n  Broadband (gas) peak:  row={broad_peak[0]}, col={broad_peak[1]}")
    print(f"  κ_model_A peak:        row={peak_A[0]}, col={peak_A[1]}")
    print(f"  κ_model_B peak:        row={peak_B[0]}, col={peak_B[1]}")

    offset_A = np.sqrt((peak_A[0]-broad_peak[0])**2 + (peak_A[1]-broad_peak[1])**2)
    offset_B = np.sqrt((peak_B[0]-broad_peak[0])**2 + (peak_B[1]-broad_peak[1])**2)
    print(f"  κ_A peak offset from gas: {offset_A:.1f} binned px ({offset_A*BIN_SIZE*0.492:.1f}\")")
    print(f"  κ_B peak offset from gas: {offset_B:.1f} binned px ({offset_B*BIN_SIZE*0.492:.1f}\")")

    print(f"\n  Figures: {FIG_CONSTRUCTION}")
    print(f"           {FIG_COMPARISON}")
    print("=" * 60)
    print("\n  Phase 2 pipeline completed successfully.")


if __name__ == "__main__":
    main()
