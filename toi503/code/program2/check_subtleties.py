import os
import glob
import numpy as np
from astropy.io import fits
from scipy.linalg import cho_solve
from fit_shadow import (
    OUT_DIR, d, v_full, dt_days, oot, in_tr, T_MID, PERIOD,
    gray_rot_fit, precompute_occulted_cells, eval_shadow_model,
    build_oot_covariance, prep_residual
)
from stress_tests import fast_fit_pro

# 1. Check P_post - P_pre difference in ccf_all and lsd_all
print("=== 1. Pre-transit (8 exp) vs Post-transit (18 exp) OOT Stability ===")
pre = oot & (dt_days < 0)
post = oot & (dt_days > 0)
for key in ["ccf_green", "ccf_red", "ccf_all", "lsd_green", "lsd_all"]:
    prep = prep_residual(d[key], eps_ld=0.49, baseline_deg=0)
    R = prep["R"]
    v_rel = prep["v_rel"]
    diff_pp = np.mean(R[post], axis=0) - np.mean(R[pre], axis=0)
    # Expected 1-sigma white-noise diff between 18 and 8 frames: sig * sqrt(1/18 + 1/8) = 0.425 * sig
    sig_frame = np.std(R[oot])
    exp_rms = sig_frame * np.sqrt(1.0/pre.sum() + 1.0/post.sum())
    # Check centroid velocity difference between post and pre
    p_pre = np.mean(d[key][pre], axis=0)
    p_post = np.mean(d[key][post], axis=0)
    v_pre = gray_rot_fit(v_full, p_pre, eps=0.49)[0]
    v_post = gray_rot_fit(v_full, p_post, eps=0.49)[0]
    print(f"  {key:10s}: RMS(post-pre)={np.std(diff_pp)*1e3:.3f}e-3 (expected {exp_rms*1e3:.3f}e-3, ratio={np.std(diff_pp)/exp_rms:.2f}) | "
          f"v0(post-pre)={v_post-v_pre:+.4f} km/s ({(v_post-v_pre)*1000:+.1f} m/s)")

# 2. Coarse 4 km/s velocity binning (near-independent bins!) as an independent likelihood check
print("\n=== 2. Coarse 4 km/s Velocity Binning Check (Near-Independent Bins) ===")
for key in ["ccf_green", "ccf_all", "lsd_green", "lsd_all", "lsdAm_all"]:
    prep = prep_residual(d[key], eps_ld=0.49, baseline_deg=0)
    # Bin every 4 consecutive 1-km/s bins (72 bins -> 18 bins of 4 km/s)
    v_rel = prep["v_rel"][:72]
    R = prep["R"][:, :72]
    D_oot = prep["D_oot"][:72]
    vb = v_rel.reshape(18, 4).mean(axis=1)
    Rb = R.reshape(len(R), 18, 4).mean(axis=2)
    Db = D_oot.reshape(18, 4).mean(axis=1)
    # Check lag-1 autocorrelation after 4 km/s binning
    Ro = Rb[oot]
    ac1 = np.mean(Ro[:, :-1] * Ro[:, 1:]) / np.mean(Ro**2)
    # Fit with simple diagonal OOT variance (no Toeplitz assumptions!)
    sig_b = np.std(Ro, axis=0, ddof=1)
    occ_it, df_it = precompute_occulted_cells(dt_days[in_tr], 7.274, 0.9667, 0.0771, 0.29, 0.35)
    R_it = Rb[in_tr]
    iv = 1.0 / (sig_b ** 2)
    chi2_null = float(np.sum((R_it ** 2) * iv[None, :]))
    def eval_c2(lg, sloc):
        M1 = eval_shadow_model(vb, occ_it, df_it, Db, prep["ew_oot"], lg, prep["vsini"], sloc, 1.0)
        mm = float(np.sum((M1 ** 2) * iv[None, :]))
        mr = float(np.sum((M1 * R_it) * iv[None, :]))
        amp = max(mr / mm, 0.0)
        return chi2_null - 2.0*amp*mr + (amp**2)*mm, amp
    l_scan = np.linspace(-15.0, 15.0, 121)
    c_scan = np.array([min(eval_c2(lg, s)[0] for s in [4.5, 5.5, 6.5, 7.5]) for lg in l_scan])
    i_m = int(np.argmin(c_scan))
    lam_b = l_scan[i_m]
    dc = c_scan - c_scan[i_m]
    ok = l_scan[dc <= 1.0]
    err_b = 0.5 * (ok.max() - ok.min())
    c_ret = min(eval_c2(lg, 6.0)[0] for lg in np.arange(90, 270, 5))
    print(f"  {key:10s}: 4km/s-binned lag1_ACF={ac1:+.2f} | lam={lam_b:+5.2f} +- {err_b:.2f} deg | dchi2_det={chi2_null-c_scan[i_m]:5.1f}, ret-pro={c_ret-c_scan[i_m]:5.1f}")

# 3. Check 25 OOT vs 26 OOT (excluding exp 7, nearest to ingress, or exp 28, nearest to egress)
print("\n=== 3. 25 OOT vs 26 OOT Mask Check (lsd_all & ccf_all) ===")
for key in ["ccf_all", "lsd_all"]:
    for lbl, drop_idx in [("26 OOT (baseline)", []), ("25 OOT (drop exp 7 -> in-tr=21)", [7]), ("25 OOT (drop exp 28 -> in-tr=21)", [28]), ("24 OOT (drop 7 & 28 -> in-tr=22)", [7, 28])]:
        oot2 = oot.copy()
        for k in drop_idx: oot2[k] = False
        in2 = ~oot2
        P = d[key]
        p_oot = np.mean(P[oot2], axis=0)
        v0, vsini, _, _, _, _ = gray_rot_fit(v_full, p_oot, eps=0.49)
        mw = (np.abs(v_full - v0) >= 45.0) & (np.abs(v_full - v0) <= 75.0)
        ml = np.abs(v_full - v0) <= 36.0
        wl = np.median(p_oot[mw])
        R = np.array([(P[i] - p_oot) - np.median((P[i] - p_oot)[mw]) for i in range(len(P))])[:, ml] / wl
        D_oot = np.maximum(wl - p_oot[ml], 0.0) / wl
        p_dict = {"v0": v0, "vsini": vsini, "v_rel": v_full[ml] - v0, "D_oot": D_oot, "ew_oot": float(np.sum(D_oot)), "R": R}
        res = fast_fit_pro(p_dict, fit_mask=in2, oot_mask_use=oot2, check_retro=True)
        print(f"  {key:8s} {lbl:34s}: lam={res['lam']:+6.2f} deg, amp={res['amp']:.2f}, dchi2_det={res['dchi2_det']:5.1f}, ret-pro={res['dchi2_ret_pro']:5.1f}")

# 4. Check exposure-by-exposure shadow centroid velocity vs time (visual numerical check!)
print("\n=== 4. Exposure-by-Exposure Shadow Peak & Centroid Velocity in lsd_all ===")
prep = prep_residual(d["lsd_all"], eps_ld=0.49, baseline_deg=0)
v_rel = prep["v_rel"]; R = prep["R"]
occ_all, df_all = precompute_occulted_cells(dt_days, 7.274, 0.9667, 0.0771, 0.29, 0.35)
# Smooth each exposure slightly in velocity (sigma=3 km/s) purely for peak readout
from scipy.ndimage import gaussian_filter1d
for i in np.where(in_tr)[0]:
    prof = gaussian_filter1d(R[i], 3.0)
    m_in = np.abs(v_rel) <= 22.0
    vp_obs = v_rel[m_in][np.argmax(prof[m_in])]
    ap_obs = np.max(prof[m_in])
    if df_all[i] > 1e-5:
        xc, yc, wc = occ_all[i]
        vp_mod = np.sum(wc * prep["vsini"] * (xc*np.cos(np.radians(1.06)) - yc*np.sin(np.radians(1.06)))) / df_all[i]
    else:
        vp_mod = np.nan
    print(f"  exp {i:2d}: dt={dt_days[i]*24:+.2f}h, df={df_all[i]*1e6:4.0f}ppm | obs_peak_v={vp_obs:+5.1f} km/s (amp={ap_obs*1e3:+.2f}e-3) | mod_v(lam=+1.1)={vp_mod:+5.1f} km/s")
