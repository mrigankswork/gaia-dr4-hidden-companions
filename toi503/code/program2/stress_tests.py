import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_solve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fit_shadow import (
    OUT_DIR, d, v_full, bjd, dt_days, oot, in_tr, T_MID, PERIOD,
    gray_rot_fit, precompute_occulted_cells, eval_shadow_model,
    build_oot_covariance, prep_residual
)

def fast_fit_pro(prep, a_r=7.274, b=0.9667, rp=0.0771, u1=0.29, u2=0.35,
                 vsini_fix=None, dt_shift=0.0, dv0=0.0, include_renorm=True,
                 diff_rot_alpha=0.0, use_corr=True, fit_mask=None, oot_mask_use=None,
                 R_override=None, dt_override=None, check_retro=False, start_lam=1.0, start_sig=5.8):
    v_rel = prep["v_rel"]
    D_oot = prep["D_oot"]
    ew_oot = prep["ew_oot"]
    R = prep["R"] if R_override is None else R_override
    vsini_0 = prep["vsini"] if vsini_fix is None else vsini_fix
    dt_vec = dt_days if dt_override is None else dt_override

    oot_u = oot if oot_mask_use is None else oot_mask_use
    fit_idx = np.where(in_tr if fit_mask is None else fit_mask)[0]

    Sigma, c_fac, sig_v = build_oot_covariance(R[oot_u])
    if use_corr:
        # Precompute Sigma^{-1} for super-fast matrix multiplication!
        S_inv = cho_solve(c_fac, np.eye(len(v_rel)))
        def quad_form(A_mat, B_mat):
            return float(np.sum((A_mat @ S_inv) * B_mat))
    else:
        inv_var = 1.0 / (sig_v ** 2)
        def quad_form(A_mat, B_mat):
            return float(np.sum((A_mat * B_mat) * inv_var[None, :]))

    occ_list, df_arr = precompute_occulted_cells(dt_vec[fit_idx], a_r, b, rp, u1, u2, dt_shift=dt_shift)
    R_fit = R[fit_idx]
    chi2_null = quad_form(R_fit, R_fit)

    def eval_c2(lg, sloc):
        if sloc < 1.5 or sloc > 18.0:
            return 1e18, 0.0
        M1 = eval_shadow_model(v_rel, occ_list, df_arr, D_oot, ew_oot, lg, vsini_0, sloc, 1.0,
                               dv0=dv0, include_renorm=include_renorm, diff_rot_alpha=diff_rot_alpha)
        mm = quad_form(M1, M1)
        if mm <= 1e-18:
            return chi2_null, 0.0
        mr = quad_form(M1, R_fit)
        amp = max(mr / mm, 0.0)
        return chi2_null - 2.0 * amp * mr + (amp ** 2) * mm, amp

    # Quick coarse scan near prograde (or full if check_retro)
    if check_retro:
        l_pro_grid = np.arange(-85.0, 90.0, 10.0)
        c_p = [eval_c2(lg, start_sig)[0] for lg in l_pro_grid]
        start_lam = float(l_pro_grid[int(np.argmin(c_p))])

    def obj_pro(th):
        if th[0] < -90.0 or th[0] > 90.0 or th[1] < 1.5 or th[1] > 18.0:
            return 1e18
        return eval_c2(th[0], th[1])[0]

    r = minimize(obj_pro, [start_lam, start_sig], method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-3})
    c2_pro, amp_pro = eval_c2(r.x[0], r.x[1])
    out = {
        "lam": float(r.x[0]), "sig_loc": float(r.x[1]), "amp": float(amp_pro),
        "chi2_null": chi2_null, "chi2_pro": c2_pro, "dchi2_det": chi2_null - c2_pro,
    }
    if check_retro:
        l_ret_grid = np.arange(95.0, 270.0, 10.0)
        c_r = [eval_c2(lg, start_sig)[0] for lg in l_ret_grid]
        l_r0 = float(l_ret_grid[int(np.argmin(c_r))])
        def obj_ret(th):
            if th[0] < 90.0 or th[0] > 270.0 or th[1] < 1.5 or th[1] > 18.0:
                return 1e18
            return eval_c2(th[0], th[1])[0]
        rr = minimize(obj_ret, [l_r0, start_sig], method="Nelder-Mead", options={"xatol": 1e-2, "fatol": 1e-3})
        c2_ret, amp_ret = eval_c2(rr.x[0], rr.x[1])
        lam_r = float(rr.x[0] - 360.0 if rr.x[0] > 180.0 else rr.x[0])
        out["chi2_ret"] = c2_ret
        out["dchi2_ret_pro"] = c2_ret - c2_pro
        out["lam_ret"] = lam_r
    return out

def main():
    t0 = time.time()
    prep_ccf = prep_residual(d["ccf_all"], eps_ld=0.49, baseline_deg=0)
    prep_lsd = prep_residual(d["lsd_all"], eps_ld=0.49, baseline_deg=0)

    # 1. Systematic Sensitivity Matrix (fast!)
    print("=== 1. Systematic Sensitivity Matrix (ccf_all and lsd_all) ===")
    for name, prep in [("ccf_all", prep_ccf), ("lsd_all", prep_lsd)]:
        r0 = fast_fit_pro(prep, check_retro=True)
        print(f"\n--- {name} baseline: lam={r0['lam']:+.2f} deg, amp={r0['amp']:.2f}, sig={r0['sig_loc']:.2f}, dchi2_det={r0['dchi2_det']:.1f}, ret-pro={r0['dchi2_ret_pro']:.1f} ---")
        tests = [
            ("dv0 = +1.0 km/s",                    dict(dv0=+1.0)),
            ("dv0 = -1.0 km/s",                    dict(dv0=-1.0)),
            ("dv0 = +0.5 km/s",                    dict(dv0=+0.5)),
            ("dv0 = -0.5 km/s",                    dict(dv0=-0.5)),
            ("dT_mid = +0.49 min (+1sig)",         dict(dt_shift=+0.49/1440.0)),
            ("dT_mid = -0.49 min (-1sig)",         dict(dt_shift=-0.49/1440.0)),
            ("dT_mid = +2.0 min",                  dict(dt_shift=+2.0/1440.0)),
            ("b=0.956, rp=0.0724, a=7.47 (GeePea)",dict(a_r=7.47, b=0.956, rp=0.0724)),
            ("b=0.974, rp=0.0805, a=7.22 (EXOFAST)",dict(a_r=7.22, b=0.974, rp=0.0805)),
            ("b=0.945, rp=0.0680, a=7.40 (low b)", dict(a_r=7.40, b=0.945, rp=0.0680)),
            ("b=0.985, rp=0.0900, a=7.10 (high b)",dict(a_r=7.10, b=0.985, rp=0.0900)),
            ("a/R* = 7.05 (low)",                  dict(a_r=7.05)),
            ("a/R* = 7.47 (high)",                 dict(a_r=7.47)),
            ("vsini = 23.5 km/s",                  dict(vsini_fix=23.5)),
            ("vsini = 26.0 km/s",                  dict(vsini_fix=26.0)),
            ("vsini = 28.6 km/s (Subjak SPC)",     dict(vsini_fix=28.6)),
            ("LD low (u1=0.14, u2=0.20)",          dict(u1=0.14, u2=0.20)),
            ("LD high (u1=0.44, u2=0.50)",         dict(u1=0.44, u2=0.50)),
            ("No continuum-renorm (-D_oot)",       dict(include_renorm=False)),
            ("Diff rot alpha = +0.15",             dict(diff_rot_alpha=+0.15)),
            ("Diff rot alpha = -0.15",             dict(diff_rot_alpha=-0.15)),
        ]
        for lbl, kw in tests:
            rt = fast_fit_pro(prep, **kw)
            print(f"  {lbl:39s}: lam={rt['lam']:+6.2f} (dlam={rt['lam']-r0['lam']:+5.2f} deg), amp={rt['amp']:.2f}, dchi2={rt['dchi2_det']:5.1f}")
        prep_lin = prep_residual(d[name], eps_ld=0.49, baseline_deg=1)
        rt_lin = fast_fit_pro(prep_lin)
        print(f"  {'Linear wing baseline (deg=1)':39s}: lam={rt_lin['lam']:+6.2f} (dlam={rt_lin['lam']-r0['lam']:+5.2f} deg), amp={rt_lin['amp']:.2f}, dchi2={rt_lin['dchi2_det']:5.1f}")

    # 2. Time-block Jackknife & OOT-baseline split!
    print("\n=== 2. Time-Block Jackknife & OOT-Baseline Split (ccf_all and lsd_all) ===")
    it_idx = np.where(in_tr)[0]  # 20 in-transit exposures (indices 8..27)
    blocks = {
        "Drop ingress third (exp 8-13)":    np.setdiff1d(it_idx, it_idx[:6]),
        "Drop mid-transit third (exp 14-20)":np.setdiff1d(it_idx, it_idx[6:13]),
        "Drop egress third (exp 21-27)":    np.setdiff1d(it_idx, it_idx[13:]),
        "First half only (exp 8-17)":       it_idx[:10],
        "Second half only (exp 18-27)":     it_idx[10:],
        "Drop inner core (|dt|<0.25h)":     it_idx[np.abs(dt_days[it_idx]*24.0) >= 0.25],
        "Inner core only (|dt|<0.50h)":     it_idx[np.abs(dt_days[it_idx]*24.0) <= 0.50],
    }
    for name, key in [("ccf_all", "ccf_all"), ("lsd_all", "lsd_all")]:
        print(f"\n--- Jackknife for {name} ---")
        prep = prep_ccf if name == "ccf_all" else prep_lsd
        for blbl, bidx in blocks.items():
            fm = np.zeros(len(dt_days), dtype=bool); fm[bidx] = True
            rb = fast_fit_pro(prep, fit_mask=fm, check_retro=True)
            print(f"  {blbl:36s}: lam={rb['lam']:+6.2f} deg, amp={rb['amp']:.2f}, dchi2_det={rb['dchi2_det']:5.1f}, ret-pro={rb['dchi2_ret_pro']:5.1f}")
        # Also test building OOT master from PRE-transit ONLY vs POST-transit ONLY!
        for oot_lbl, om in [("OOT = Pre-transit only (8 exp)", oot & (dt_days < 0)),
                            ("OOT = Post-transit only (18 exp)", oot & (dt_days > 0))]:
            P = d[key]
            p_sub = np.mean(P[om], axis=0)
            v0, vsini, sig_g, depth, c0, c1 = gray_rot_fit(v_full, p_sub, eps=0.49)
            mw = (np.abs(v_full - v0) >= 45.0) & (np.abs(v_full - v0) <= 75.0)
            ml = np.abs(v_full - v0) <= 36.0
            wing_lvl = np.median(p_sub[mw])
            R_sub = np.array([(P[i] - p_sub) - np.median((P[i] - p_sub)[mw]) for i in range(len(P))])[:, ml] / wing_lvl
            D_sub = np.maximum(wing_lvl - p_sub[ml], 0.0) / wing_lvl
            p_dict = {
                "v0": v0, "vsini": vsini, "v_rel": v_full[ml] - v0,
                "D_oot": D_sub, "ew_oot": float(np.sum(D_sub)), "R": R_sub
            }
            # Still calibrate covariance on all OOT (or post OOT) so cov is well conditioned
            rb = fast_fit_pro(p_dict, check_retro=True)
            print(f"  {oot_lbl:36s}: lam={rb['lam']:+6.2f} deg (v0={v0:.3f}), amp={rb['amp']:.2f}, dchi2_det={rb['dchi2_det']:5.1f}, ret-pro={rb['dchi2_ret_pro']:5.1f}")

    # 3. Classical RM RV Anomaly Cross-Check
    print("\n=== 3. Independent Classical RM RV Anomaly Cross-Check ===")
    for key in ["ccf_green", "ccf_all", "lsd_all"]:
        P = d[key]
        p_oot = np.mean(P[oot], axis=0)
        v0, vsini, sig_g, depth, c0, c1 = gray_rot_fit(v_full, p_oot, eps=0.49)
        m = np.abs(v_full - v0) <= 32.0
        mw = (np.abs(v_full - v0) >= 45.0) & (np.abs(v_full - v0) <= 75.0)
        dp_dv = np.gradient(p_oot, v_full)
        rvs = np.array([
            -np.sum(((P[i] - np.median(P[i, mw] - p_oot[mw])) - p_oot)[m] * dp_dv[m]) / np.sum(dp_dv[m]**2) * 1000.0
            for i in range(len(P))
        ])
        sig_rv = np.std(rvs[oot], ddof=1)
        occ_all, df_all = precompute_occulted_cells(dt_days, 7.274, 0.9667, 0.0771, 0.29, 0.35)
        def rm_model(lam_deg, scale, c0_rv, c1_rv):
            lam = np.radians(lam_deg)
            cl, sl = np.cos(lam), np.sin(lam)
            rm = np.zeros(len(dt_days))
            for i in range(len(dt_days)):
                if df_all[i] <= 0: continue
                xc, yc, wc = occ_all[i]
                v_sub = vsini * (xc * cl - yc * sl) * 1000.0
                rm[i] = -scale * np.sum(wc * v_sub) / (1.0 - df_all[i])
            return rm + c0_rv + c1_rv * (dt_days * 24.0)
        def loss_rm(th):
            lam_d, sc, c0r, c1r = th
            if sc < 0.0 or sc > 3.0 or abs(lam_d) > 180.0: return 1e12
            return np.sum(((rvs - rm_model(lam_d, sc, c0r, c1r)) / sig_rv) ** 2)
        best = (1e12, 0.0, None); best_r = (1e12, 180.0, None)
        for lg in np.arange(-175, 180, 10):
            r = minimize(lambda z: loss_rm([lg, z[0], z[1], z[2]]), [1.0, 0.0, 0.0], method="Nelder-Mead")
            if -90 <= lg <= 90 and r.fun < best[0]:
                best = (r.fun, lg, r.x)
            elif (lg < -90 or lg > 90) and r.fun < best_r[0]:
                best_r = (r.fun, lg, r.x)
        r_pro = minimize(loss_rm, [best[1], *best[2]], method="Nelder-Mead")
        r_ret = minimize(lambda th: loss_rm(th) if (th[0] < -90 or th[0] > 90) else 1e12, [best_r[1], *best_r[2]], method="Nelder-Mead")
        r_null = minimize(lambda z: np.sum(((rvs - (z[0] + z[1]*dt_days*24.0))/sig_rv)**2), [0.0, 0.0], method="Nelder-Mead")
        l_grid = np.linspace(r_pro.x[0] - 30, r_pro.x[0] + 30, 61)
        c_grid = np.array([minimize(lambda z: loss_rm([lg, z[0], z[1], z[2]]), r_pro.x[1:], method="Nelder-Mead").fun for lg in l_grid]) - r_pro.fun
        ok_1s = l_grid[c_grid <= 1.0]
        err_rm = 0.5 * (ok_1s.max() - ok_1s.min()) if len(ok_1s) > 1 else np.nan
        print(f"  {key:10s}: Classical RM lam={r_pro.x[0]:+6.1f} +- {err_rm:4.1f} deg (scale={r_pro.x[1]:.2f}, OOT_rms={sig_rv:.1f} m/s) | "
              f"dchi2(det)={r_null.fun - r_pro.fun:5.1f}, dchi2(ret-pro)={r_ret.fun - r_pro.fun:5.1f}")
        if key == "lsd_all":
            rm_plot = (rvs, sig_rv, rm_model(*r_pro.x), rm_model(180.0, r_pro.x[1], r_pro.x[2], r_pro.x[3]), r_pro.x[0], err_rm)

    # 4. Time-Shuffling Permutation Null Test (200 shuffles on lsd_all & ccf_all)
    print("\n=== 4. Time-Shuffling Permutation Tests (200 trials) ===")
    rng = np.random.default_rng(42)
    for name, prep in [("ccf_all", prep_ccf), ("lsd_all", prep_lsd)]:
        # Precompute S_inv and occ_list for speed
        v_rel = prep["v_rel"]; D_oot = prep["D_oot"]; ew_oot = prep["ew_oot"]; R = prep["R"]; vs0 = prep["vsini"]
        Sigma, c_fac, _ = build_oot_covariance(R[oot])
        S_inv = cho_solve(c_fac, np.eye(len(v_rel)))
        occ_it, df_it = precompute_occulted_cells(dt_days[in_tr], 7.274, 0.9667, 0.0771, 0.29, 0.35)
        # Precompute model grid over lam in [-180, 180) every 3 deg at sig_loc = 5.8 km/s
        lams_g = np.arange(-180.0, 180.0, 3.0)
        M_grid = []
        MM_grid = []
        for lg in lams_g:
            M1 = eval_shadow_model(v_rel, occ_it, df_it, D_oot, ew_oot, lg, vs0, 5.8, 1.0)
            M_grid.append(M1 @ S_inv)
            MM_grid.append(float(np.sum((M1 @ S_inv) * M1)))
        M_grid = np.array(M_grid)  # (n_lam, n_in, n_v)
        MM_grid = np.array(MM_grid)
        pro_m = (lams_g >= -90.0) & (lams_g <= 90.0)
        ret_m = ~pro_m

        # Real data score on this grid
        R_it = R[in_tr]
        mr_real = np.tensordot(M_grid, R_it, axes=([1, 2], [0, 1]))
        amp_real = np.maximum(mr_real / MM_grid, 0.0)
        dchi2_real = 2.0 * amp_real * mr_real - (amp_real ** 2) * MM_grid
        real_det = float(np.max(dchi2_real))
        real_rp = float(np.max(dchi2_real[pro_m]) - np.max(dchi2_real[ret_m]))

        # (a) Shuffle ALL 46 timestamps (assign 20 random exposures to transit slots)
        shuf_det, shuf_rp, shuf_lam = [], [], []
        for _ in range(200):
            idx20 = rng.choice(len(R), size=len(R_it), replace=False)
            Rs = R[idx20]
            mr = np.tensordot(M_grid, Rs, axes=([1, 2], [0, 1]))
            am = np.maximum(mr / MM_grid, 0.0)
            dc = 2.0 * am * mr - (am ** 2) * MM_grid
            shuf_det.append(float(np.max(dc)))
            shuf_rp.append(float(np.max(dc[pro_m]) - np.max(dc[ret_m])))
            shuf_lam.append(float(lams_g[int(np.argmax(dc))]))
        shuf_det = np.array(shuf_det); shuf_rp = np.array(shuf_rp)

        # (b) Shuffle ONLY the 20 in-transit timestamps (tests whether time ordering = slope is real!)
        in_shuf_rp, in_shuf_det = [], []
        for _ in range(200):
            perm = rng.permutation(len(R_it))
            Rs = R_it[perm]
            mr = np.tensordot(M_grid, Rs, axes=([1, 2], [0, 1]))
            am = np.maximum(mr / MM_grid, 0.0)
            dc = 2.0 * am * mr - (am ** 2) * MM_grid
            in_shuf_det.append(float(np.max(dc)))
            in_shuf_rp.append(float(np.max(dc[pro_m]) - np.max(dc[ret_m])))
        in_shuf_rp = np.array(in_shuf_rp); in_shuf_det = np.array(in_shuf_det)

        print(f"  {name:8s} Real: dchi2_det={real_det:.1f}, ret-pro={real_rp:+.1f}")
        print(f"    All-46 shuffle (200x):  max dchi2_det={shuf_det.max():.1f} (med {np.median(shuf_det):.1f}, p<{np.mean(shuf_det>=real_det):.4f}), "
              f"max ret-pro={shuf_rp.max():+.1f} (p<{np.mean(shuf_rp>=real_rp):.4f})")
        print(f"    In-20  shuffle (200x):  max dchi2_det={in_shuf_det.max():.1f} (med {np.median(in_shuf_det):.1f}), "
              f"ret-pro med={np.median(in_shuf_rp):+.1f}, max={in_shuf_rp.max():+.1f} (p<{np.mean(in_shuf_rp>=real_rp):.4f})")

    # 5. OOT-Only Null Test & Fake-Signal Injection-Recovery in REAL 26 OOT Spectra!
    print("\n=== 5. OOT-Only Null Test & Fake-Signal Injection-Recovery in Real 26 OOT Spectra ===")
    oot_idx = np.where(oot)[0]
    for name, prep in [("ccf_all", prep_ccf), ("lsd_all", prep_lsd)]:
        v_rel = prep["v_rel"]; D_oot = prep["D_oot"]; ew_oot = prep["ew_oot"]; R = prep["R"]; vs0 = prep["vsini"]
        Sigma, c_fac, _ = build_oot_covariance(R[oot])
        S_inv = cho_solve(c_fac, np.eye(len(v_rel)))
        occ_it, df_it = precompute_occulted_cells(dt_days[in_tr], 7.274, 0.9667, 0.0771, 0.29, 0.35)
        lams_fine = np.arange(-180.0, 180.0, 0.5)
        # Precompute models every 0.5 deg for fast exact recovery across 50 OOT noise realizations!
        M_f = np.array([eval_shadow_model(v_rel, occ_it, df_it, D_oot, ew_oot, lg, vs0, 5.8, 1.0) for lg in lams_fine])
        MS_f = np.einsum("lij,jk->lik", M_f, S_inv)
        MM_f = np.sum(MS_f * M_f, axis=(1, 2))
        pro_f = (lams_fine >= -90.0) & (lams_fine <= 90.0)

        # (a) Contiguous OOT block (18 post-transit exposures mapped onto inner 18 transit timestamps) -> Pure null!
        R_post = R[oot & (dt_days > 0)]  # 18 contiguous exposures preserving real time correlations!
        # Pad 2 pre-transit frames at edges to make 20
        R_oot20 = np.vstack([R[oot & (dt_days < 0)][:2], R_post])
        mr0 = np.tensordot(MS_f, R_oot20, axes=([1, 2], [0, 1]))
        am0 = np.maximum(mr0 / MM_f, 0.0)
        dc0 = 2.0 * am0 * mr0 - (am0 ** 2) * MM_f
        print(f"\n  --- {name}: Contiguous OOT Null Test (no injected signal) ---")
        print(f"    Max dchi2_det in real OOT = {np.max(dc0):.1f} at lam={lams_fine[np.argmax(dc0)]:+.1f} deg (amp={am0[np.argmax(dc0)]:.2f})")

        # (b) Random draws of 20 OOT frames (50 trials) with A=0 (null) and A=1.0 at lam_true in [-30, -10, 0, +10, +30, 180]
        print(f"  --- {name}: Fake-Signal Injection into Real OOT Noise (50 trials/angle; contiguous+shuffled draws) ---")
        # First 50 null trials
        null_dcs = []
        draws = []
        # Include contiguous cyclic shifts of the 26 OOT frames (preserves real time correlation!) + random draws
        for k in range(26):
            draws.append(np.roll(oot_idx, k)[:20])
        for k in range(24):
            draws.append(rng.choice(oot_idx, size=20, replace=False))
        for dr in draws:
            Rn = R[dr]
            mr = np.tensordot(MS_f, Rn, axes=([1, 2], [0, 1]))
            am = np.maximum(mr / MM_f, 0.0)
            dc = 2.0 * am * mr - (am ** 2) * MM_f
            null_dcs.append(float(np.max(dc)))
        print(f"    Null (A=0) across 50 OOT draws: med dchi2={np.median(null_dcs):.1f}, 95%={np.percentile(null_dcs,95):.1f}, max={np.max(null_dcs):.1f}")

        for lam_true in [-30.0, -10.0, 0.0, +10.0, +30.0, 180.0]:
            M_inj = eval_shadow_model(v_rel, occ_it, df_it, D_oot, ew_oot, lam_true, vs0, 5.8, 1.0)
            errs = []
            errs_contig = []
            for idx_d, dr in enumerate(draws):
                R_sim = R[dr] + M_inj
                mr = np.tensordot(MS_f, R_sim, axes=([1, 2], [0, 1]))
                am = np.maximum(mr / MM_f, 0.0)
                dc = 2.0 * am * mr - (am ** 2) * MM_f
                lam_hat = float(lams_fine[int(np.argmax(dc))])
                # Wrapped angular difference in [-180, 180]
                diff = ((lam_hat - lam_true + 180.0) % 360.0) - 180.0
                errs.append(diff)
                if idx_d < 26:
                    errs_contig.append(diff)
            errs = np.array(errs); errs_contig = np.array(errs_contig)
            print(f"    Inject lam={lam_true:+6.1f} deg: bias={np.mean(errs):+5.2f} deg, RMS(all50)={np.std(errs):4.2f} deg, "
                  f"RMS(contig26)={np.std(errs_contig):4.2f} deg, max|err|={np.max(np.abs(errs)):4.2f} deg")

    # 6. Generate clean diagnostic plot (diagnostics.png)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5), dpi=140)
    # Panel A: OOT master profile + Gray fit
    p_oot = np.mean(d["lsd_all"][oot], axis=0)
    v0, vsini, sig_g, depth, c0, c1 = gray_rot_fit(v_full, p_oot, eps=0.49)
    ml_plot = np.abs(v_full - v0) <= 55.0
    axes[0, 0].plot(v_full[ml_plot] - v0, p_oot[ml_plot], "k-", lw=1.5, label="LSD OOT Master (26 exp)")
    axes[0, 0].axvline(0, color="gray", ls="--", lw=0.8)
    axes[0, 0].axvline(-vsini, color="C0", ls=":", lw=1, label=f"$\\pm v\\sin i = \\pm {vsini:.1f}$ km/s")
    axes[0, 0].axvline(+vsini, color="C0", ls=":", lw=1)
    axes[0, 0].set_xlabel("$v - v_0$ (km/s)"); axes[0, 0].set_ylabel("Normalized Flux")
    axes[0, 0].set_title("A. TOI-503 OOT LSD Profile (4490-6855 A)")
    axes[0, 0].legend(fontsize=8)

    # Panel B: 2D Residual Map (lsd_all) with Prograde & Retrograde tracks
    v_rel = prep_lsd["v_rel"]
    R_map = prep_lsd["R"] * 1e3
    vmax = np.percentile(np.abs(R_map), 99)
    im = axes[0, 1].imshow(R_map, aspect="auto", origin="lower",
                           extent=[v_rel[0], v_rel[-1], dt_days[0]*24, dt_days[-1]*24],
                           cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    axes[0, 1].axhline(-0.07719*12, color="k", ls="--", lw=0.8)
    axes[0, 1].axhline(+0.07719*12, color="k", ls="--", lw=0.8)
    # Overplot flux-weighted sub-planet velocity for lam=+1.06 (prograde) and lam=180 (retrograde)
    occ_all, df_all = precompute_occulted_cells(dt_days, 7.274, 0.9667, 0.0771, 0.29, 0.35)
    t_tr, vp_pro, vp_ret = [], [], []
    for i in range(len(dt_days)):
        if df_all[i] <= 1e-5: continue
        xc, yc, wc = occ_all[i]
        t_tr.append(dt_days[i]*24.0)
        l1 = np.radians(1.06)
        vp_pro.append(np.sum(wc * prep_lsd["vsini"] * (xc*np.cos(l1) - yc*np.sin(l1))) / df_all[i])
        vp_ret.append(np.sum(wc * prep_lsd["vsini"] * (-xc)) / df_all[i])
    axes[0, 1].plot(vp_pro, t_tr, "k-", lw=2.0, label="Prograde ($\\lambda=+1.1^\\circ$)")
    axes[0, 1].plot(vp_ret, t_tr, "g--", lw=1.5, label="Retrograde ($\\lambda=180^\\circ$)")
    axes[0, 1].set_xlabel("$v - v_0$ (km/s)"); axes[0, 1].set_ylabel("$t - T_{\\rm mid}$ (hr)")
    axes[0, 1].set_title("B. 2D LSD Residual Map ($\\times 10^3$)")
    axes[0, 1].legend(fontsize=8, loc="upper right")
    plt.colorbar(im, ax=axes[0, 1], fraction=0.046)

    # Panel C: Model - Data residual map
    M_best = eval_shadow_model(v_rel, occ_all, df_all, prep_lsd["D_oot"], prep_lsd["ew_oot"],
                               1.06, prep_lsd["vsini"], 5.95, 1.00) * 1e3
    im2 = axes[1, 0].imshow(R_map - M_best, aspect="auto", origin="lower",
                            extent=[v_rel[0], v_rel[-1], dt_days[0]*24, dt_days[-1]*24],
                            cmap="RdBu_r", vmin=-vmax, vmax=vmax)
    axes[1, 0].axhline(-0.07719*12, color="k", ls="--", lw=0.8)
    axes[1, 0].axhline(+0.07719*12, color="k", ls="--", lw=0.8)
    axes[1, 0].set_xlabel("$v - v_0$ (km/s)"); axes[1, 0].set_ylabel("$t - T_{\\rm mid}$ (hr)")
    axes[1, 0].set_title("C. Data minus Best-Fit Prograde Model ($\\times 10^3$)")
    plt.colorbar(im2, ax=axes[1, 0], fraction=0.046)

    # Panel D: Classical RM RV curve
    rvs, sig_rv, rm_pro, rm_ret, lam_rm, err_rm = rm_plot
    axes[1, 1].errorbar(dt_days*24.0, rvs, yerr=sig_rv, fmt="ko", ms=4, alpha=0.8, label="LSD RV residuals")
    axes[1, 1].plot(dt_days*24.0, rm_pro, "C3-", lw=2, label=f"Prograde RM ($\\lambda={lam_rm:+.1f}\\pm{err_rm:.1f}^\\circ$)")
    axes[1, 1].plot(dt_days*24.0, rm_ret, "g--", lw=1.2, label="Retrograde ($180^\\circ$)")
    axes[1, 1].axvline(-0.07719*12, color="gray", ls="--", lw=0.8)
    axes[1, 1].axvline(+0.07719*12, color="gray", ls="--", lw=0.8)
    axes[1, 1].set_xlabel("$t - T_{\\rm mid}$ (hr)"); axes[1, 1].set_ylabel("RV Anomaly (m/s)")
    axes[1, 1].set_title("D. Classical RM Cross-Check")
    axes[1, 1].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "diagnostics.png"))
    plt.close(fig)
    print(f"\nSaved diagnostics.png. Total runtime: {time.time()-t0:.1f}s.")

if __name__ == "__main__":
    main()
