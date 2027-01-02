import glob
import os
import time
import numpy as np
from astropy.io import fits
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks
from scipy.linalg import solve

L1_DIR = "./astra/l1"
OUT_DIR = "./check-503"
C_KMS = 299792.458

# Load TESS ephemeris
ephem = np.load(os.path.join(OUT_DIR, "tess_ephem.npz"))
T_MID = float(ephem["tkpf"])
PERIOD = float(ephem["per"])
K_ORB = 4.640  # km/s (Subjak et al. 2020: 4640 +- 30 m/s)

# Mask windows in VACUUM Angstroms (Balmer, Na D, strong tellurics)
MASK_WINDOWS = [
    (4820.0, 4905.0),  # H-beta (4862.68 vac)
    (5875.0, 5915.0),  # Na D + telluric
    (6275.0, 6325.0),  # O2 gamma telluric
    (6510.0, 6615.0),  # H-alpha (6564.61 vac)
    (6860.0, 7400.0),  # O2 B-band + H2O
    (7580.0, 7710.0),  # O2 A-band
    (8100.0, 8380.0),  # H2O
]

def in_mask(w):
    m = np.zeros_like(w, dtype=bool)
    for w1, w2 in MASK_WINDOWS:
        m |= (w >= w1) & (w <= w2)
    return m

def load_kpf_spectrum(path):
    """Return dict with green/red wave, flux, var, cal, sky, bjd, bcv, expt, airmass."""
    with fits.open(path) as hdul:
        h0 = hdul[0].header
        bc = hdul["BARY_CORR"].data
        out = {
            "file": os.path.basename(path),
            "expt": float(h0.get("ELAPSED", 0.0)),
            "airmass": float(h0.get("AIRMASS", 0.0)),
            "bjd_g": bc["PHOTON_BJD"][:35].astype(np.float64),
            "bjd_r": bc["PHOTON_BJD"][35:].astype(np.float64),
            "bcv_g": bc["BARYVEL"][:35].astype(np.float64) / 1000.0,  # km/s
            "bcv_r": bc["BARYVEL"][35:].astype(np.float64) / 1000.0,  # km/s
        }
        for arm in ["GREEN", "RED"]:
            # Inverse-variance weighted combination of the 3 science slices interpolated onto slice 1 wave
            # Note: KPF wavelengths decrease with pixel index; reverse to strictly increasing!
            w1 = hdul[f"{arm}_SCI_WAVE1"].data.astype(np.float64)[:, ::-1]
            f_sum = np.zeros_like(w1)
            w_sum = np.zeros_like(w1)
            for s in [1, 2, 3]:
                ws = hdul[f"{arm}_SCI_WAVE{s}"].data.astype(np.float64)[:, ::-1]
                fs = hdul[f"{arm}_SCI_FLUX{s}"].data.astype(np.float64)[:, ::-1]
                vs = hdul[f"{arm}_SCI_VAR{s}"].data.astype(np.float64)[:, ::-1]
                if s > 1:
                    fs_i = np.empty_like(w1)
                    vs_i = np.empty_like(w1)
                    for o in range(w1.shape[0]):
                        ok = np.isfinite(ws[o]) & np.isfinite(fs[o]) & np.isfinite(vs[o]) & (vs[o] > 0)
                        if ok.sum() > 100:
                            fs_i[o] = np.interp(w1[o], ws[o][ok], fs[o][ok], left=np.nan, right=np.nan)
                            vs_i[o] = np.interp(w1[o], ws[o][ok], vs[o][ok], left=np.nan, right=np.nan)
                        else:
                            fs_i[o] = np.nan; vs_i[o] = np.nan
                    fs, vs = fs_i, vs_i
                ok = np.isfinite(fs) & np.isfinite(vs) & (vs > 0)
                iv = np.where(ok, 1.0 / np.maximum(vs, 1e-6), 0.0)
                f_sum += np.where(ok, fs * iv, 0.0)
                w_sum += iv
            flux = np.where(w_sum > 0, f_sum / np.maximum(w_sum, 1e-12), np.nan)
            var = np.where(w_sum > 0, 1.0 / np.maximum(w_sum, 1e-12), np.nan)
            out[f"{arm.lower()}_wave"] = w1
            out[f"{arm.lower()}_flux"] = flux
            out[f"{arm.lower()}_var"] = var
            out[f"{arm.lower()}_cal"] = hdul[f"{arm}_CAL_FLUX"].data.astype(np.float64)[:, ::-1]
    return out

def check_etalon_drift(specs):
    """Measure instrumental RV drift from simultaneous etalon (CAL_FLUX) relative to exp 0."""
    # Use Green order 20 and Red order 8
    drifts_g, drifts_r = [], []
    ref_g = specs[0]["green_cal"][20, 400:3680]
    w_g = specs[0]["green_wave"][20, 400:3680]
    ref_r = specs[0]["red_cal"][8, 400:3680]
    w_r = specs[0]["red_wave"][8, 400:3680]
    # Finite-difference linearized shift estimator on sharp etalon peaks
    for arr, ref, w, out_list in [( "green_cal", ref_g, w_g, drifts_g), ("red_cal", ref_r, w_r, drifts_r)]:
        ok = np.isfinite(ref) & (ref > 0)
        r0 = ref / np.nanmedian(ref)
        dr_dw = np.gradient(r0, w)
        dv_dw = C_KMS / w
        dr_dv = dr_dw / dv_dw  # d(flux)/d(v in km/s)
        m = ok & np.isfinite(dr_dv) & (np.abs(dr_dv) > np.nanpercentile(np.abs(dr_dv), 50))
        for sp in specs:
            f = sp[arr][20 if arr == "green_cal" else 8, 400:3680]
            f0 = f / np.nanmedian(f)
            mm = m & np.isfinite(f0)
            # f0(v) ~ r0(v - dv) ~ r0(v) - dv * dr_dv
            dv = -np.sum((f0[mm] - r0[mm]) * dr_dv[mm]) / np.sum(dr_dv[mm] ** 2)
            out_list.append(dv * 1000.0)  # m/s
    drifts_g = np.array(drifts_g)
    drifts_r = np.array(drifts_r)
    print(f"Etalon drift across night: GREEN std={np.std(drifts_g):.2f} m/s (range {drifts_g.min():+.2f}..{drifts_g.max():+.2f} m/s), "
          f"RED std={np.std(drifts_r):.2f} m/s (range {drifts_r.min():+.2f}..{drifts_r.max():+.2f} m/s)")
    return drifts_g, drifts_r

def build_47uma_line_list(f47_list):
    """Build an independent narrow optical metal line list from same-night HD 95128 (47 UMa)."""
    specs47 = [load_kpf_spectrum(f) for f in f47_list]
    # Measure 47 UMa RV using known vacuum atomic lines: Mg I b (5185.048, 5174.125), Fe I 5271.003, Na D1/D2 (5897.558, 5891.583)
    # Actually let's use isolated clean vacuum lines: Mg I 5174.125, Mg I 5185.048, Fe I 5329.519, Ca I 6163.878, Fe I 6432.628
    # First coadd 47 UMa in barycentric frame
    lines_w, lines_d, lines_arm, lines_ord = [], [], [], []
    # Find RV of 47 UMa from Na D2 (5891.5833 vac) & Mg b1 (5185.048 vac)
    sp0 = specs47[0]
    rv_ests = []
    for arm, o_idx, w_vac in [("green", 18, 5185.048), ("green", 18, 5174.125), ("green", 33, 5891.5833), ("green", 33, 5897.5581)]:
        w = sp0[f"{arm}_wave"][o_idx] * (1.0 + sp0[f"bcv_{arm[0]}"][o_idx] / C_KMS)
        f = sp0[f"{arm}_flux"][o_idx]
        m = (w > w_vac - 1.5) & (w < w_vac + 1.5) & np.isfinite(f)
        if m.sum() > 20:
            w_min = w[m][np.argmin(f[m])]
            rv_ests.append(C_KMS * (w_min - w_vac) / w_vac)
    rv47 = float(np.median(rv_ests))
    print(f"47 UMa measured barycentric RV = {rv47:.3f} km/s (from {len(rv_ests)} check lines: {[round(x,2) for x in rv_ests]})")

    for arm, n_ord in [("green", 35), ("red", 14)]:  # Red 0..13 covers 5985-6920 A (telluric-clean up to 6860 A)
        for o in range(n_ord):
            if arm == "green" and o == 0:
                continue  # low SNR blue edge
            w_ref = specs47[0][f"{arm}_wave"][o]
            # Shift to 47 UMa rest frame
            w_rest = w_ref * (1.0 + (specs47[0][f"bcv_{arm[0]}"][o] - rv47) / C_KMS)
            f_stack = np.zeros_like(w_ref)
            for sp in specs47:
                w_sp = sp[f"{arm}_wave"][o] * (1.0 + (sp[f"bcv_{arm[0]}"][o] - rv47) / C_KMS)
                ok = np.isfinite(sp[f"{arm}_flux"][o])
                f_stack += np.interp(w_rest, w_sp[ok], sp[f"{arm}_flux"][o][ok])
            f_stack /= len(specs47)
            # Trim edges
            sl = slice(180, -180)
            w_o = w_rest[sl]; f_o = f_stack[sl]
            # Upper-envelope continuum (rolling 95th percentile smoothed)
            n_seg = 12
            xs = np.linspace(0, len(w_o) - 1, n_seg + 1, dtype=int)
            cx, cy = [], []
            for k in range(n_seg):
                seg = f_o[xs[k]:xs[k+1]]
                cx.append(np.median(w_o[xs[k]:xs[k+1]]))
                cy.append(np.nanpercentile(seg, 96))
            cont = np.polyval(np.polyfit(cx, cy, 3), w_o)
            fn = f_o / cont
            depth = 1.0 - fn
            # Smooth slightly (1.5 pix) to locate clean line centers
            d_sm = gaussian_filter1d(depth, 1.5)
            peaks, props = find_peaks(d_sm, height=0.10, prominence=0.06, distance=12)
            for p in peaks:
                wp = w_o[p]
                if in_mask(np.array([wp]))[0]:
                    continue
                if wp < 4490.0 or wp > 6855.0:
                    continue
                # Parabolic refinement around peak
                if 2 <= p < len(w_o) - 2:
                    yy = d_sm[p-2:p+3]
                    xx = w_o[p-2:p+3] - wp
                    c2 = np.polyfit(xx, yy, 2)
                    if c2[0] < 0:
                        wp = wp - c2[1] / (2 * c2[0])
                dp = float(min(depth[p], 0.85))
                if dp < 0.08:
                    continue
                lines_w.append(wp)
                lines_d.append(dp)
                lines_arm.append(arm)
                lines_ord.append(o)
    lines_w = np.array(lines_w)
    lines_d = np.array(lines_d)
    # Deduplicate overlapping order edges (keep strongest / within 0.08 A)
    idx = np.argsort(lines_w)
    lines_w, lines_d = lines_w[idx], lines_d[idx]
    keep = np.ones(len(lines_w), dtype=bool)
    for i in range(1, len(lines_w)):
        if lines_w[i] - lines_w[i-1] < 0.08:
            if lines_d[i] > lines_d[i-1]:
                keep[i-1] = False
            else:
                keep[i] = False
    lines_w, lines_d = lines_w[keep], lines_d[keep]
    print(f"47 UMa empirical line list: {len(lines_w)} lines in 4490-6855 A "
          f"(Blue-Green <5200: {(lines_w<5200).sum()}, Yellow-Green 5200-5980: {((lines_w>=5200)&(lines_w<5980)).sum()}, "
          f"Red >=6000: {(lines_w>=6000).sum()})")
    return lines_w, lines_d

def normalize_orders_differential(specs, arm, oot_mask):
    """
    Differential continuum normalization per order:
    1) Compute median OOT flux per order -> smooth upper-envelope continuum C_master(w).
    2) For each exposure, compute ratio F_i(w) / F_oot_med(w), fit a smooth degree-3 polynomial
       (removing airmass/blaze tilt cleanly without touching 26 km/s lines!), and normalize:
       fn_i(w) = F_i(w) / (C_master(w) * ratio_poly_i(w)).
    """
    n_exp = len(specs)
    n_ord = specs[0][f"{arm}_wave"].shape[0]
    n_pix = specs[0][f"{arm}_wave"].shape[1]
    norm_flux = np.full((n_exp, n_ord, n_pix), np.nan)
    norm_ivar = np.zeros((n_exp, n_ord, n_pix))

    for o in range(n_ord):
        # Reference wavelength grid for order o
        w0 = specs[0][f"{arm}_wave"][o]
        # Stack OOT spectra (scaled by median flux)
        oot_stack = []
        for i in np.where(oot_mask)[0]:
            f = specs[i][f"{arm}_flux"][o]
            med = np.nanmedian(f[300:-300])
            if np.isfinite(med) and med > 0:
                oot_stack.append(f / med)
        f_oot = np.nanmedian(oot_stack, axis=0)

        # Smooth upper envelope of f_oot on [150:-150]
        sl = slice(150, -150)
        ws = w0[sl]; fs = f_oot[sl]
        # Divide into 10 segments, take 92nd percentile (broad A-star lines need wide bins!)
        n_seg = 10
        xs = np.linspace(0, len(ws) - 1, n_seg + 1, dtype=int)
        cx, cy = [], []
        for k in range(n_seg):
            seg_w = ws[xs[k]:xs[k+1]]
            seg_f = fs[xs[k]:xs[k+1]]
            ok = np.isfinite(seg_f) & (~in_mask(seg_w))
            if ok.sum() > 20:
                cx.append(np.median(seg_w[ok]))
                cy.append(np.nanpercentile(seg_f[ok], 94))
        if len(cx) < 4:
            continue
        x_norm = (w0 - np.median(ws)) / (ws[-1] - ws[0])
        cx_norm = (np.array(cx) - np.median(ws)) / (ws[-1] - ws[0])
        c_coef = np.polyfit(cx_norm, cy, min(3, len(cx) - 1))
        c_master = np.polyval(c_coef, x_norm)

        for i in range(n_exp):
            fi = specs[i][f"{arm}_flux"][o]
            vi = specs[i][f"{arm}_var"][o]
            med = np.nanmedian(fi[300:-300])
            if not np.isfinite(med) or med <= 0:
                continue
            fi_s = fi / med
            vi_s = vi / (med ** 2)
            ratio = fi_s / np.where(f_oot > 0.1, f_oot, np.nan)
            ok = np.isfinite(ratio) & np.isfinite(vi_s) & (vi_s > 0) & (~in_mask(w0))
            ok[:150] = False; ok[-150:] = False
            if ok.sum() < 500:
                continue
            # Robust polynomial fit to ratio (sigma-clip cosmic rays / outliers)
            r_med = np.nanmedian(ratio[ok])
            r_mad = 1.4826 * np.nanmedian(np.abs(ratio[ok] - r_med))
            ok2 = ok & (np.abs(ratio - r_med) < 5 * max(r_mad, 0.005))
            p_rat = np.polyval(np.polyfit(x_norm[ok2], ratio[ok2], 3), x_norm)
            denom = c_master * p_rat
            fn = fi_s / denom
            vn = vi_s / (denom ** 2)
            # Clip extreme pixel outliers (cosmic rays)
            good = np.isfinite(fn) & np.isfinite(vn) & (vn > 0) & (fn > 0.05) & (fn < 1.30) & (~in_mask(w0))
            good[:150] = False; good[-150:] = False
            norm_flux[i, o] = np.where(good, fn, np.nan)
            norm_ivar[i, o] = np.where(good, 1.0 / vn, 0.0)
    return norm_flux, norm_ivar

def compute_ccf_and_lsd(specs, nf_g, ni_g, nf_r, ni_r, lines_w, lines_d, v_grid, band_range, oot_mask,
                        do_lsd=True, lsd_reg=1e-2, reweight_oot=False):
    """
    Compute weighted CCF and regularized LSD on v_grid for all exposures in band_range=(wmin, wmax).
    Returns:
      ccf: (n_exp, n_v) in normalized-flux units (1 = continuum, <1 = absorption)
      lsd: (n_exp, n_v) in normalized-flux units (1 - Z(v))
    """
    wmin, wmax = band_range
    m_line = (lines_w >= wmin) & (lines_w <= wmax)
    lw = lines_w[m_line]
    ld = lines_d[m_line]
    n_exp = len(specs)
    n_v = len(v_grid)
    dv = v_grid[1] - v_grid[0]

    # Collect per-exposure stellar-rest-frame wavelengths & normalized depths (1 - flux)
    # Build pixel lists per order that intersect [wmin, wmax]
    order_list = []
    for arm, nf, ni in [("green", nf_g, ni_g), ("red", nf_r, ni_r)]:
        n_ord = nf.shape[1]
        for o in range(n_ord):
            w0 = specs[0][f"{arm}_wave"][o]
            if np.nanmax(w0) < wmin or np.nanmin(w0) > wmax:
                continue
            if np.sum(ni[0, o] > 0) < 300:
                continue
            order_list.append((arm, o))

    # Optional: reweight line depths strictly from OOT coadded TOI-503 spectrum (for Mask B, Am-star tuned)
    if reweight_oot:
        # Estimate TOI-503 OOT depth at each line position (smoothed over +-15 km/s)
        # First need approximate systemic RV of TOI-503 (~ +29.5 km/s from FIES Table 6, we refine via quick CCF)
        ccf_tmp = np.zeros(n_v)
        wsum_tmp = 0.0
        for i in np.where(oot_mask)[0][:6]:
            t_bjd = float(np.nanmedian(specs[i]["bjd_g"]))
            v_orb = -K_ORB * np.sin(2.0 * np.pi * (t_bjd - T_MID) / PERIOD)
            for arm, o in order_list:
                w_obs = specs[i][f"{arm}_wave"][o]
                bcv = specs[i][f"bcv_{arm[0]}"][o]
                w_star = w_obs * (1.0 + (bcv - v_orb) / C_KMS)
                f = (nf_g if arm == "green" else nf_r)[i, o]
                iv = (ni_g if arm == "green" else ni_r)[i, o]
                ok = (iv > 0) & (w_star >= wmin) & (w_star <= wmax)
                if ok.sum() < 200:
                    continue
                lo = (lw >= w_star[ok].min() + 1.5) & (lw <= w_star[ok].max() - 1.5)
                if lo.sum() == 0:
                    continue
                fn_i = interp1d(w_star[ok], 1.0 - f[ok], bounds_error=False, fill_value=0.0)
                w_shift = lw[lo][:, None] * (1.0 + v_grid[None, :] / C_KMS)
                vals = fn_i(w_shift)
                ccf_tmp += np.sum(ld[lo][:, None] * vals, axis=0)
                wsum_tmp += np.sum(ld[lo])
        v_sys_est = v_grid[np.argmax(ccf_tmp)]
        # Now measure OOT TOI-503 depth at each line center (shifted by v_sys_est)
        d_am = np.zeros_like(ld)
        c_am = np.zeros_like(ld)
        for i in np.where(oot_mask)[0]:
            t_bjd = float(np.nanmedian(specs[i]["bjd_g"]))
            v_orb = -K_ORB * np.sin(2.0 * np.pi * (t_bjd - T_MID) / PERIOD)
            for arm, o in order_list:
                w_obs = specs[i][f"{arm}_wave"][o]
                bcv = specs[i][f"bcv_{arm[0]}"][o]
                w_star = w_obs * (1.0 + (bcv - v_orb - v_sys_est) / C_KMS)
                f = (nf_g if arm == "green" else nf_r)[i, o]
                iv = (ni_g if arm == "green" else ni_r)[i, o]
                ok = (iv > 0) & (w_star >= wmin) & (w_star <= wmax)
                if ok.sum() < 200:
                    continue
                lo = np.where((lw >= w_star[ok].min() + 0.5) & (lw <= w_star[ok].max() - 0.5))[0]
                if len(lo) == 0:
                    continue
                # Average depth within +-10 km/s of each line center
                fn_i = interp1d(w_star[ok], 1.0 - f[ok], bounds_error=False, fill_value=np.nan)
                for j in lo:
                    wj = lw[j] * (1.0 + np.linspace(-8.0, 8.0, 5) / C_KMS)
                    val = np.nanmean(fn_i(wj))
                    if np.isfinite(val):
                        d_am[j] += val
                        c_am[j] += 1.0
        d_am = np.where(c_am > 0, d_am / np.maximum(c_am, 1.0), 0.0)
        # Keep only lines with clear TOI-503 OOT absorption (>0.025) and smooth weight
        keep = d_am > 0.025
        lw = lw[keep]
        ld = np.clip(d_am[keep], 0.025, 0.50)

    # Now compute CCF and (optionally) regularized LSD per exposure
    ccf_all = np.zeros((n_exp, n_v))
    lsd_all = np.zeros((n_exp, n_v)) if do_lsd else None

    # Pre-construct smoothness + ridge regularization matrix for LSD: R = alpha * I + beta * D2^T D2
    if do_lsd:
        D2 = np.zeros((n_v - 2, n_v))
        for k in range(n_v - 2):
            D2[k, k] = 1.0; D2[k, k+1] = -2.0; D2[k, k+2] = 1.0
        Reg_base = 0.05 * np.eye(n_v) + 1.0 * (D2.T @ D2)

    for i in range(n_exp):
        t_bjd = float(np.nanmedian(specs[i]["bjd_g"]))
        v_orb = -K_ORB * np.sin(2.0 * np.pi * (t_bjd - T_MID) / PERIOD)

        # Accumulate M^T W y and M^T W M (where y = 1 - flux, W = ivar)
        # Notice: CCF is literally proportional to M^T W y / sum(W * d^2), while LSD solves (M^T W M + reg) Z = M^T W y!
        MTWy = np.zeros(n_v)
        MTWM = np.zeros((n_v, n_v)) if do_lsd else None
        ccf_num = np.zeros(n_v)
        ccf_den = np.zeros(n_v)

        for arm, o in order_list:
            w_obs = specs[i][f"{arm}_wave"][o]
            bcv = specs[i][f"bcv_{arm[0]}"][o]
            w_star = w_obs * (1.0 + (bcv - v_orb) / C_KMS)
            f = (nf_g if arm == "green" else nf_r)[i, o]
            iv = (ni_g if arm == "green" else ni_r)[i, o]
            ok = (iv > 0) & (w_star >= wmin) & (w_star <= wmax)
            if ok.sum() < 200:
                continue
            w_ok = w_star[ok]
            y_ok = 1.0 - f[ok]
            iv_ok = iv[ok]
            # Normalize ivar slightly so no single crazy pixel dominates
            iv_cap = np.percentile(iv_ok, 95) * 3.0
            iv_ok = np.minimum(iv_ok, iv_cap)

            # Lines falling in this order (with velocity margin)
            v_lo, v_hi = v_grid[0], v_grid[-1]
            lo = (lw * (1.0 + v_lo / C_KMS) >= w_ok[0]) & (lw * (1.0 + v_hi / C_KMS) <= w_ok[-1])
            lw_o = lw[lo]; ld_o = ld[lo]
            if len(lw_o) == 0:
                continue

            # Weighted CCF via fast interpolation of y_ok and iv_ok
            f_y = interp1d(w_ok, y_ok * iv_ok, bounds_error=False, fill_value=0.0)
            f_iv = interp1d(w_ok, iv_ok, bounds_error=False, fill_value=0.0)
            w_shift = lw_o[:, None] * (1.0 + v_grid[None, :] / C_KMS)
            ccf_num += np.sum(ld_o[:, None] * f_y(w_shift), axis=0)
            ccf_den += np.sum(ld_o[:, None] * f_iv(w_shift), axis=0)

            if do_lsd:
                # Build sparse linear-interpolation design matrix M (n_pix_ok x n_v) using fast vectorized binning
                # For each line l, pixel p has v = c * (w_ok[p] / lw_o[l] - 1)
                # Only pixels within [v_lo, v_hi] of line l contribute!
                # Vectorize over lines (typically 20-80 lines per order)
                M = np.zeros((len(w_ok), n_v))
                for wl, dl in zip(lw_o, ld_o):
                    w1_l = wl * (1.0 + v_lo / C_KMS)
                    w2_l = wl * (1.0 + v_hi / C_KMS)
                    p1 = np.searchsorted(w_ok, w1_l)
                    p2 = np.searchsorted(w_ok, w2_l)
                    if p2 <= p1:
                        continue
                    vp = C_KMS * (w_ok[p1:p2] / wl - 1.0)
                    u = (vp - v_lo) / dv
                    k0 = np.floor(u).astype(int)
                    frac = u - k0
                    valid = (k0 >= 0) & (k0 < n_v - 1)
                    if not np.any(valid):
                        continue
                    ps = np.arange(p1, p2)[valid]
                    k0v = k0[valid]; fv = frac[valid]
                    M[ps, k0v] += dl * (1.0 - fv)
                    M[ps, k0v + 1] += dl * fv
                # Accumulate normal equations
                Mw = M * iv_ok[:, None]
                MTWy += Mw.T @ y_ok
                MTWM += Mw.T @ M

        ccf_depth = ccf_num / np.maximum(ccf_den, 1e-12)
        ccf_all[i] = 1.0 - ccf_depth

        if do_lsd:
            # Scale regularization relative to median diagonal of MTWM
            diag_scale = np.median(np.diag(MTWM))
            A_mat = MTWM + (lsd_reg * diag_scale) * Reg_base
            z = solve(A_mat, MTWy, assume_a="pos")
            lsd_all[i] = 1.0 - z

    return ccf_all, lsd_all, len(lw)

def main():
    t_start = time.time()
    all_l1 = sorted(glob.glob(os.path.join(L1_DIR, "KP.20250210.*_L1.fits")))
    toi_files, f47_files = [], []
    for f in all_l1:
        h = fits.getheader(f, 0)
        obj = h.get("OBJECT", "")
        if obj == "TOI-503" and float(h.get("ELAPSED", 0.0)) > 100.0:
            toi_files.append(f)
        elif obj == "95128":
            f47_files.append(f)
    print(f"Loading {len(toi_files)} TOI-503 exposures and {len(f47_files)} 47 UMa exposures...")
    specs = [load_kpf_spectrum(f) for f in toi_files]
    bjd = np.array([float(np.nanmedian(s["bjd_g"])) for s in specs])
    bcv = np.array([float(np.nanmedian(s["bcv_g"])) for s in specs])
    airmass = np.array([s["airmass"] for s in specs])
    dt_days = bjd - T_MID
    t14 = 0.07719
    # Conservative OOT: exposure midpoint outside T14/2 + 0.0025 d (so 300s exposure doesn't touch transit)
    oot_mask = np.abs(dt_days) > (t14 / 2.0 + 0.0025)
    print(f"OOT mask: {oot_mask.sum()} OOT exposures (pre={(dt_days < -(t14/2+0.0025)).sum()}, "
          f"post={(dt_days > (t14/2+0.0025)).sum()}), in-transit={(~oot_mask).sum()}")

    # 1. Check etalon drift
    drift_g, drift_r = check_etalon_drift(specs)

    # 2. Build 47 UMa empirical line list
    lines_w, lines_d = build_47uma_line_list(f47_files)

    # 3. Differential continuum normalization
    print("Performing differential continuum normalization...")
    nf_g, ni_g = normalize_orders_differential(specs, "green", oot_mask)
    nf_r, ni_r = normalize_orders_differential(specs, "red", oot_mask)

    # Velocity grid centered roughly on TOI-503's systemic RV (~+29 km/s from FIES)
    # First run a coarse wide CCF on Green to locate exact v_sys so v_grid is cleanly centered!
    v_coarse = np.arange(-40.0, 100.0, 2.0)
    ccf_c, _, _ = compute_ccf_and_lsd(specs[:6], nf_g[:6], ni_g[:6], nf_r[:6], ni_r[:6],
                                      lines_w, lines_d, v_coarse, (4490.0, 5980.0), np.ones(6, dtype=bool), do_lsd=False)
    v_center = float(v_coarse[np.argmin(np.mean(ccf_c, axis=0))])
    print(f"Coarse systemic RV center of TOI-503 (barycentric, relative to 47 UMa rest frame): {v_center:.2f} km/s")

    # Fine velocity grid: +-90 km/s around v_center in 1.0 km/s steps (181 points)
    v_grid = v_center + np.arange(-90.0, 90.5, 1.0)

    bands = {
        "blue":   (4490.0, 5200.0),
        "yellow": (5200.0, 5980.0),
        "green":  (4490.0, 5980.0),
        "red":    (5995.0, 6855.0),
        "all":    (4490.0, 6855.0),
    }

    results = {
        "bjd": bjd, "dt_days": dt_days, "bcv": bcv, "airmass": airmass,
        "oot_mask": oot_mask, "v_grid": v_grid, "v_center": v_center,
        "drift_g": drift_g, "drift_r": drift_r,
        "T_MID": T_MID, "PERIOD": PERIOD, "K_ORB": K_ORB,
    }

    for bname, brange in bands.items():
        t0 = time.time()
        ccf, lsd, nl = compute_ccf_and_lsd(specs, nf_g, ni_g, nf_r, ni_r, lines_w, lines_d,
                                           v_grid, brange, oot_mask, do_lsd=True, lsd_reg=1e-2, reweight_oot=False)
        results[f"ccf_{bname}"] = ccf
        results[f"lsd_{bname}"] = lsd
        # Print basic OOT profile diagnostics (depth, OOT RMS)
        ccf_oot = np.mean(ccf[oot_mask], axis=0)
        lsd_oot = np.mean(lsd[oot_mask], axis=0)
        ccf_res_oot = ccf[oot_mask] - ccf_oot[None, :]
        lsd_res_oot = lsd[oot_mask] - lsd_oot[None, :]
        in_line = np.abs(v_grid - v_center) < 35.0
        print(f"Band {bname:6s} ({brange[0]:.0f}-{brange[1]:.0f} A, {nl:4d} lines) [{time.time()-t0:.1f}s]: "
              f"CCF depth={1-ccf_oot.min():.4f}, OOT RMS(line)={np.std(ccf_res_oot[:, in_line]):.5f}; "
              f"LSD depth={1-lsd_oot.min():.4f}, OOT RMS(line)={np.std(lsd_res_oot[:, in_line]):.5f}")

    # Also compute Mask B (Am-star OOT-reweighted lines) for green, red, all!
    for bname in ["green", "red", "all"]:
        brange = bands[bname]
        t0 = time.time()
        ccf_b, lsd_b, nl_b = compute_ccf_and_lsd(specs, nf_g, ni_g, nf_r, ni_r, lines_w, lines_d,
                                                 v_grid, brange, oot_mask, do_lsd=True, lsd_reg=1e-2, reweight_oot=True)
        results[f"ccfAm_{bname}"] = ccf_b
        results[f"lsdAm_{bname}"] = lsd_b
        lsd_oot = np.mean(lsd_b[oot_mask], axis=0)
        lsd_res_oot = lsd_b[oot_mask] - lsd_oot[None, :]
        in_line = np.abs(v_grid - v_center) < 35.0
        print(f"Band {bname:6s} [Am-mask] ({nl_b:4d} lines) [{time.time()-t0:.1f}s]: "
              f"LSD depth={1-lsd_oot.min():.4f}, OOT RMS(line)={np.std(lsd_res_oot[:, in_line]):.5f}")

    np.savez(os.path.join(OUT_DIR, "profiles.npz"), **results)
    print(f"Saved profiles.npz in {time.time()-t_start:.1f}s.")

if __name__ == "__main__":
    main()
