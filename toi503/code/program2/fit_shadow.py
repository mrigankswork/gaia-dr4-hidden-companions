import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import cho_factor, cho_solve

OUT_DIR = "./check-503"
d = np.load(os.path.join(OUT_DIR, "profiles.npz"))
v_full = d["v_grid"]
bjd = d["bjd"]
dt_days = d["dt_days"]
oot = d["oot_mask"]
in_tr = ~oot
T_MID = float(d["T_MID"])
PERIOD = float(d["PERIOD"])
EXPT_DAYS = 300.0 / 86400.0

# Precompute fine unit-disk grid for planet overlap (21x21 inside unit circle -> ~349 pts)
_g = np.linspace(-1.0 + 1.0/21.0, 1.0 - 1.0/21.0, 21)
_gx, _gy = np.meshgrid(_g, _g)
_gm = (_gx**2 + _gy**2) <= 1.0
PX_UNIT = _gx[_gm]
PY_UNIT = _gy[_gm]
DP_AREA_UNIT = (2.0 / 21.0) ** 2  # area per cell in unit planet radius

# 5-point Gauss-Legendre offsets across [-0.5, +0.5] exposure
_gl_x, _gl_w = np.polynomial.legendre.leggauss(5)
SUB_DT = 0.5 * EXPT_DAYS * _gl_x
SUB_W = 0.5 * _gl_w

def gray_rot_fit(v_grid, p_oot, eps=0.50):
    vmin = v_grid[np.argmin(p_oot)]
    m = np.abs(v_grid - vmin) <= 65.0
    vm, pm = v_grid[m], p_oot[m]
    v_fine = np.arange(vm[0] - 20.0, vm[-1] + 20.01, 0.25)

    def make_prof(v0, vsini, sig_g, depth, c0, c1):
        x = (v_fine - v0) / max(vsini, 1.0)
        mm = np.abs(x) < 1.0
        g_rot = np.zeros_like(v_fine)
        xm = x[mm]
        g_rot[mm] = (2.0*(1.0 - eps)*np.sqrt(1.0 - xm**2) + 0.5*np.pi*eps*(1.0 - xm**2)) / (np.pi*vsini*(1.0 - eps/3.0))
        n_hw = int(np.ceil(5.0 * max(sig_g, 0.5) / 0.25))
        vk = np.arange(-n_hw, n_hw + 1) * 0.25
        kern = np.exp(-0.5 * (vk / max(sig_g, 0.5))**2)
        kern /= np.sum(kern)
        prof = np.convolve(g_rot, kern, mode="same")
        prof /= np.max(prof)
        return c0 + c1 * (vm - v0) / 100.0 - depth * np.interp(vm, v_fine, prof)

    def loss(th):
        v0, vsini, sig_g, depth, c0, c1 = th
        if vsini < 12 or vsini > 45 or sig_g < 1.0 or sig_g > 15.0 or depth < 0.01 or depth > 1.0:
            return 1e9
        return np.sum((pm - make_prof(v0, vsini, sig_g, depth, c0, c1)) ** 2)

    x0 = [vmin, 25.0, 4.5, np.percentile(pm, 90) - pm.min(), np.percentile(pm, 90), 0.0]
    r = minimize(loss, x0, method="Nelder-Mead", options={"maxiter": 4000})
    r = minimize(loss, r.x, method="Powell")
    return r.x  # v0, vsini, sig_g, depth, c0, c1

def precompute_occulted_cells(dt_arr, a_r, b, rp, u1, u2, dt_shift=0.0):
    """
    For each exposure in dt_arr, precompute the 2D occulted stellar surface coordinates (x, y),
    weights w = sub_w * I(mu) * dA / F_star, and total flux decrement df(t).
    """
    cosi = b / a_r
    F_star = np.pi * (1.0 - u1 / 3.0 - u2 / 6.0)
    dA = DP_AREA_UNIT * (rp ** 2)
    occ_list = []
    df_arr = np.zeros(len(dt_arr))
    for i, dt in enumerate(dt_arr):
        xs_all, ys_all, ws_all = [], [], []
        df_i = 0.0
        for sd, sw in zip(SUB_DT, SUB_W):
            ph = 2.0 * np.pi * (dt + dt_shift + sd) / PERIOD
            xp = a_r * np.sin(ph)
            yp = a_r * np.cos(ph) * cosi
            if np.hypot(xp, yp) >= 1.0 + rp:
                continue
            xc = xp + rp * PX_UNIT
            yc = yp + rp * PY_UNIT
            r2 = xc**2 + yc**2
            inside = r2 < 1.0
            if not np.any(inside):
                continue
            xc = xc[inside]; yc = yc[inside]
            mu = np.sqrt(1.0 - r2[inside])
            I_mu = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu)**2
            w_cell = sw * I_mu * dA / F_star
            df_i += np.sum(w_cell)
            xs_all.append(xc); ys_all.append(yc); ws_all.append(w_cell)
        df_arr[i] = df_i
        if xs_all:
            occ_list.append((np.concatenate(xs_all), np.concatenate(ys_all), np.concatenate(ws_all)))
        else:
            occ_list.append((np.empty(0), np.empty(0), np.empty(0)))
    return occ_list, df_arr

def eval_shadow_model(v_rel, occ_list, df_arr, D_oot, ew_oot, lam_deg, vsini, sig_loc, amp,
                      dv0=0.0, include_renorm=True, diff_rot_alpha=0.0):
    """
    Evaluate 2D disk-integrated missing-light residual model M(t, v) on v_rel = v - v0.
    Standard convention: v_sub = dv0 + vsini * (x * cos(lam) - y * sin(lam)) * (1 - alpha * y_rot^2).
    """
    n_t = len(occ_list)
    n_v = len(v_rel)
    M = np.zeros((n_t, n_v))
    lam = np.radians(lam_deg)
    cl, sl = np.cos(lam), np.sin(lam)
    inv_2s2 = 0.5 / (sig_loc ** 2)
    norm_g = 1.0 / (np.sqrt(2.0 * np.pi) * sig_loc)

    for i in range(n_t):
        df = df_arr[i]
        if df <= 0.0:
            continue
        xc, yc, wc = occ_list[i]
        x_rot = xc * cl - yc * sl
        if diff_rot_alpha != 0.0:
            y_rot = xc * sl + yc * cl
            v_sub = dv0 + vsini * x_rot * (1.0 - diff_rot_alpha * (y_rot ** 2))
        else:
            v_sub = dv0 + vsini * x_rot
        # Sum wc * Gaussian(v_rel - v_sub) -> shape (n_v,)
        # Vectorized: (n_cells, n_v)
        diff = v_rel[None, :] - v_sub[:, None]
        g_sum = np.sum(wc[:, None] * np.exp(-inv_2s2 * (diff ** 2)), axis=0) * norm_g
        # Exact normalized-flux residual: (1 / (1 - df)) * [ew_oot * g_sum - df * D_oot]
        # Note: sum(wc) == df, so g_sum = df * G_occ(v)
        if include_renorm:
            M[i] = amp * (ew_oot * g_sum - df * D_oot) / (1.0 - df)
        else:
            M[i] = amp * (ew_oot * g_sum) / (1.0 - df)
    return M

def build_oot_covariance(R_oot, max_lag=12):
    """
    Build well-conditioned Toeplitz empirical velocity covariance matrix from OOT residuals.
    Uses Bartlett-tapered empirical autocorrelation so Sigma is guaranteed SPD.
    """
    n_oot, n_v = R_oot.shape
    # Local variance per velocity bin (smoothed slightly across 5 bins for stability)
    var_v = np.var(R_oot, axis=0, ddof=1)
    # Pool global variance with mild per-bin variation
    sig_v = np.sqrt(0.7 * np.mean(var_v) + 0.3 * var_v)
    Z = R_oot / sig_v[None, :]
    acf = np.zeros(n_v)
    acf[0] = 1.0
    for lag in range(1, min(max_lag, n_v)):
        c = np.mean(Z[:, :-lag] * Z[:, lag:])
        # Bartlett taper guarantees positive semi-definiteness!
        taper = 1.0 - lag / float(max_lag)
        acf[lag] = c * taper
    idx = np.abs(np.arange(n_v)[:, None] - np.arange(n_v)[None, :])
    Corr = acf[idx]
    # Small ridge if needed for numerical safety
    Corr = 0.98 * Corr + 0.02 * np.eye(n_v)
    Sigma = (sig_v[:, None] * sig_v[None, :]) * Corr
    # Effective dof inflation factor
    c_fac = cho_factor(Sigma)
    # Verify OOT chi2/dof ~ 1
    oot_chi2 = 0.0
    for i in range(n_oot):
        oot_chi2 += R_oot[i] @ cho_solve(c_fac, R_oot[i])
    scale = np.sqrt(oot_chi2 / (n_oot * n_v))
    Sigma *= (scale ** 2)
    c_fac = cho_factor(Sigma)
    return Sigma, c_fac, sig_v

def prep_residual(P, eps_ld=0.50, baseline_deg=0):
    p_oot = np.mean(P[oot], axis=0)
    v0, vsini, sig_g, depth, c0, c1 = gray_rot_fit(v_full, p_oot, eps=eps_ld)
    mw = (np.abs(v_full - v0) >= 45.0) & (np.abs(v_full - v0) <= 75.0)
    R = np.zeros_like(P)
    for i in range(len(P)):
        diff = P[i] - p_oot
        if baseline_deg == 0:
            R[i] = diff - np.median(diff[mw])
        else:
            coef = np.polyfit(v_full[mw] - v0, diff[mw], baseline_deg)
            R[i] = diff - np.polyval(coef, v_full - v0)
    # Crop to line region |v - v0| <= 36 km/s
    ml = np.abs(v_full - v0) <= 36.0
    v_rel = v_full[ml] - v0
    # Continuum-referenced OOT depth profile D_oot(v) and EW (in km/s)
    wing_lvl = np.median(p_oot[mw])
    D_oot = np.maximum(wing_lvl - p_oot[ml], 0.0) / wing_lvl
    dv = v_full[1] - v_full[0]
    ew_oot = float(np.sum(D_oot) * dv)
    R_line = R[:, ml] / wing_lvl
    return {
        "v0": v0, "vsini": vsini, "sig_g": sig_g, "depth": depth / wing_lvl,
        "v_rel": v_rel, "D_oot": D_oot, "ew_oot": ew_oot, "R": R_line,
    }

def fit_band(prep, a_r=7.274, b=0.9667, rp=0.0771, u1=0.28, u2=0.35,
             vsini_fix=None, dt_shift=0.0, dv0=0.0, include_renorm=True,
             diff_rot_alpha=0.0, use_corr=True, use_mask=None, diff_mask=None):
    """
    Fit 2D Doppler shadow to in-transit (or selected) exposures.
    Note: amp is solved analytically (linear least squares!) at every (lam, sig_loc, vsini)!
    """
    v_rel = prep["v_rel"]
    D_oot = prep["D_oot"]
    ew_oot = prep["ew_oot"]
    R = prep["R"]
    vsini_0 = prep["vsini"] if vsini_fix is None else vsini_fix

    oot_use = oot if diff_mask is None else diff_mask
    fit_idx = np.where(in_tr if use_mask is None else use_mask)[0]

    Sigma, c_fac, sig_v = build_oot_covariance(R[oot_use])
    if use_corr:
        def quad_form(A_mat, B_mat):
            # sum_i A_i^T Sigma^{-1} B_i
            val = 0.0
            for k in range(A_mat.shape[0]):
                val += np.dot(A_mat[k], cho_solve(c_fac, B_mat[k]))
            return val
    else:
        inv_var = 1.0 / (sig_v ** 2)
        def quad_form(A_mat, B_mat):
            return float(np.sum((A_mat * B_mat) * inv_var[None, :]))

    occ_list, df_arr = precompute_occulted_cells(dt_days[fit_idx], a_r, b, rp, u1, u2, dt_shift=dt_shift)
    R_fit = R[fit_idx]
    chi2_null = quad_form(R_fit, R_fit)

    def eval_chi2_at(lam_deg, sig_loc, vsini_val, positive_amp=True):
        M1 = eval_shadow_model(v_rel, occ_list, df_arr, D_oot, ew_oot, lam_deg, vsini_val, sig_loc, 1.0,
                               dv0=dv0, include_renorm=include_renorm, diff_rot_alpha=diff_rot_alpha)
        mm = quad_form(M1, M1)
        if mm <= 1e-18:
            return chi2_null, 0.0
        mr = quad_form(M1, R_fit)
        amp = mr / mm
        if positive_amp and amp < 0.0:
            amp = 0.0
        chi2 = chi2_null - 2.0 * amp * mr + (amp ** 2) * mm
        return chi2, amp

    # Coarse grid scan over lam in [-180, 180] every 5 deg & sig_loc in [3, 5, 7, 9]
    lam_grid = np.arange(-180.0, 180.0, 5.0)
    best_pro = (1e18, 0.0, 5.0, 1.0)
    best_ret = (1e18, 180.0, 5.0, 1.0)
    for sloc in [3.5, 5.5, 8.0]:
        for lg in lam_grid:
            c2, a_hat = eval_chi2_at(lg, sloc, vsini_0)
            if -90.0 <= lg <= 90.0:
                if c2 < best_pro[0]:
                    best_pro = (c2, lg, sloc, a_hat)
            else:
                if c2 < best_ret[0]:
                    best_ret = (c2, lg, sloc, a_hat)

    # Fine 2D refinement around prograde and retrograde minima
    def refine(start_lam, start_sig, lo_lam, hi_lam, free_vsini=False):
        if not free_vsini:
            def obj(th):
                lg, sloc = th
                if lg < lo_lam or lg > hi_lam or sloc < 1.5 or sloc > 18.0:
                    return 1e18
                return eval_chi2_at(lg, sloc, vsini_0)[0]
            r = minimize(obj, [start_lam, start_sig], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4})
            c2, a_hat = eval_chi2_at(r.x[0], r.x[1], vsini_0)
            return c2, float(r.x[0]), float(r.x[1]), float(vsini_0), float(a_hat)
        else:
            def obj(th):
                lg, sloc, vs = th
                if lg < lo_lam or lg > hi_lam or sloc < 1.5 or sloc > 18.0 or vs < 12.0 or vs > 40.0:
                    return 1e18
                return eval_chi2_at(lg, sloc, vs)[0]
            r = minimize(obj, [start_lam, start_sig, vsini_0], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-4})
            c2, a_hat = eval_chi2_at(r.x[0], r.x[1], r.x[2])
            return c2, float(r.x[0]), float(r.x[1]), float(r.x[2]), float(a_hat)

    c2_pro, lam_pro, sig_pro, vs_pro, amp_pro = refine(best_pro[1], best_pro[2], -90.0, 90.0, free_vsini=False)
    # Retrograde wrap: map [90, 270] cleanly
    ret_init = best_ret[1] if best_ret[1] >= 90.0 else best_ret[1] + 360.0
    c2_ret, lam_ret, sig_ret, vs_ret, amp_ret = refine(ret_init, best_ret[2], 90.0, 270.0, free_vsini=False)
    if lam_ret > 180.0:
        lam_ret -= 360.0

    # Profile-likelihood 1-sigma error on lam (profiling over sig_loc and amp!)
    def profile_chi2(lg):
        def obj_s(s_arr):
            if s_arr[0] < 1.5 or s_arr[0] > 18.0: return 1e18
            return eval_chi2_at(lg, s_arr[0], vsini_0)[0]
        rs = minimize(obj_s, [sig_pro], method="Nelder-Mead", options={"xatol": 1e-2})
        return float(rs.fun)

    # Scan +-15 deg in 0.5 deg steps to find exact dchi2 = 1 crossings
    l_scan = np.linspace(lam_pro - 18.0, lam_pro + 18.0, 73)
    c_scan = np.array([profile_chi2(lg) for lg in l_scan])
    c_min = min(c2_pro, float(np.min(c_scan)))
    dc = c_scan - c_min
    # Left and right crossings of dc = 1.0
    i_min = int(np.argmin(dc))
    l_lo, l_hi = lam_pro - 18.0, lam_pro + 18.0
    for k in range(i_min, 0, -1):
        if dc[k-1] >= 1.0 and dc[k] < 1.0:
            l_lo = l_scan[k] + (l_scan[k-1] - l_scan[k]) * (1.0 - dc[k]) / (dc[k-1] - dc[k])
            break
    for k in range(i_min, len(dc) - 1):
        if dc[k+1] >= 1.0 and dc[k] < 1.0:
            l_hi = l_scan[k] + (l_scan[k+1] - l_scan[k]) * (1.0 - dc[k]) / (dc[k+1] - dc[k])
            break
    err_minus = lam_pro - l_lo
    err_plus = l_hi - lam_pro

    # Also test free vsini
    c2_fv, lam_fv, sig_fv, vs_fv, amp_fv = refine(lam_pro, sig_pro, -90.0, 90.0, free_vsini=True)

    return {
        "chi2_null": chi2_null, "chi2_pro": c2_pro, "chi2_ret": c2_ret,
        "dchi2_det": chi2_null - c2_pro, "dchi2_ret_pro": c2_ret - c2_pro,
        "lam": lam_pro, "err_m": err_minus, "err_p": err_plus, "err_sym": 0.5*(err_minus + err_plus),
        "sig_loc": sig_pro, "amp": amp_pro, "vsini_used": vs_pro,
        "lam_ret": lam_ret, "amp_ret": amp_ret,
        "lam_fv": lam_fv, "vs_fv": vs_fv, "dchi2_fv": c2_pro - c2_fv,
        "dof": len(fit_idx) * len(v_rel),
    }

def main():
    t0 = time.time()
    # Band-specific optical limb darkening (Claret 2017, Teff=7650, logg=4.2, [Fe/H]=+0.3)
    ld_map = {
        "blue":   (0.36, 0.36, 0.55),
        "yellow": (0.28, 0.35, 0.48),
        "green":  (0.31, 0.35, 0.51),
        "red":    (0.20, 0.35, 0.41),
        "all":    (0.29, 0.35, 0.49),
    }

    print("=== 1. Main 2D Doppler Shadow Fits Across All Bands & Methods (Correlated OOT Covariance) ===")
    summary = {}
    for key in ["ccf_blue", "ccf_yellow", "ccf_green", "ccf_red", "ccf_all",
                "lsd_blue", "lsd_yellow", "lsd_green", "lsd_red", "lsd_all",
                "lsdAm_green", "lsdAm_red", "lsdAm_all"]:
        bname = key.split("_")[1]
        u1, u2, eps_ld = ld_map[bname]
        prep = prep_residual(d[key], eps_ld=eps_ld, baseline_deg=0)
        res = fit_band(prep, u1=u1, u2=u2, use_corr=True)
        summary[key] = (prep, res)
        print(f"{key:12s} | v0={prep['v0']:6.3f} vsini={prep['vsini']:5.2f} | "
              f"lam={res['lam']:+6.2f} (-{res['err_m']:.2f}/+{res['err_p']:.2f}) deg | "
              f"amp={res['amp']:.2f} sig={res['sig_loc']:4.2f} | "
              f"dchi2(det)={res['dchi2_det']:6.1f} dchi2(ret-pro)={res['dchi2_ret_pro']:6.1f} | "
              f"free_vs: lam={res['lam_fv']:+6.2f} vs={res['vs_fv']:5.2f}")

    # Compare white-noise (diagonal) vs correlated-noise errors on ccf_all and lsd_all
    print("\n=== 2. Correlated vs Diagonal (White-Noise) Error Comparison ===")
    for key in ["ccf_green", "ccf_all", "lsd_all"]:
        bname = key.split("_")[1]
        u1, u2, eps_ld = ld_map[bname]
        prep = summary[key][0]
        r_corr = summary[key][1]
        r_diag = fit_band(prep, u1=u1, u2=u2, use_corr=False)
        print(f"{key:10s}: CORR lam={r_corr['lam']:+.2f}+-{r_corr['err_sym']:.2f} (dchi2_det={r_corr['dchi2_det']:.1f}, ret-pro={r_corr['dchi2_ret_pro']:.1f}) | "
              f"DIAG lam={r_diag['lam']:+.2f}+-{r_diag['err_sym']:.2f} (dchi2_det={r_diag['dchi2_det']:.1f}, ret-pro={r_diag['dchi2_ret_pro']:.1f})")

    # 3. Exact Sensitivity Matrix on ccf_all and lsd_all (including d(lam)/d(v0)!)
    print("\n=== 3. Systematic Sensitivity Matrix (on ccf_all and lsd_all) ===")
    for key in ["ccf_all", "lsd_all"]:
        prep = summary[key][0]
        r0 = summary[key][1]
        u1, u2, eps_ld = ld_map["all"]
        print(f"\n--- Sensitivity for {key} (baseline lam = {r0['lam']:+.2f} deg) ---")
        tests = [
            ("dv0 = +1.0 km/s",        dict(dv0=+1.0)),
            ("dv0 = -1.0 km/s",        dict(dv0=-1.0)),
            ("dv0 = +0.5 km/s",        dict(dv0=+0.5)),
            ("dv0 = -0.5 km/s",        dict(dv0=-0.5)),
            ("dT_mid = +0.49 min",     dict(dt_shift=+0.49/1440.0)),
            ("dT_mid = -0.49 min",     dict(dt_shift=-0.49/1440.0)),
            ("dT_mid = +2.0 min",      dict(dt_shift=+2.0/1440.0)),
            ("b=0.956, rp=0.0724 (Subjak GeePea)", dict(a_r=7.47, b=0.956, rp=0.0724)),
            ("b=0.974, rp=0.0805 (Subjak EXOFAST)",dict(a_r=7.22, b=0.974, rp=0.0805)),
            ("b=0.945, rp=0.0680 (low b)",         dict(a_r=7.40, b=0.945, rp=0.0680)),
            ("b=0.985, rp=0.0900 (high b)",        dict(a_r=7.10, b=0.985, rp=0.0900)),
            ("a/R* = 7.05 (low)",                  dict(a_r=7.05)),
            ("a/R* = 7.47 (high)",                 dict(a_r=7.47)),
            ("vsini = 23.5 km/s",                  dict(vsini_fix=23.5)),
            ("vsini = 26.0 km/s",                  dict(vsini_fix=26.0)),
            ("vsini = 28.6 km/s (Subjak SPC)",     dict(vsini_fix=28.6)),
            ("LD low (u1=0.14, u2=0.20)",          dict(u1=0.14, u2=0.20)),
            ("LD high (u1=0.44, u2=0.50)",         dict(u1=0.44, u2=0.50)),
            ("No continuum-renorm term",           dict(include_renorm=False)),
            ("Diff rot alpha = 0.15",              dict(diff_rot_alpha=0.15)),
            ("Diff rot alpha = -0.15",             dict(diff_rot_alpha=-0.15)),
        ]
        for label, kw in tests:
            kw_full = dict(u1=u1, u2=u2, use_corr=True)
            kw_full.update(kw)
            rt = fit_band(prep, **kw_full)
            print(f"  {label:38s}: lam={rt['lam']:+6.2f} (dlam={rt['lam']-r0['lam']:+6.2f} deg), amp={rt['amp']:.2f}, dchi2_det={rt['dchi2_det']:5.1f}")
        # Also test linear wing baseline subtraction (deg=1)
        prep_lin = prep_residual(d[key], eps_ld=eps_ld, baseline_deg=1)
        rt_lin = fit_band(prep_lin, u1=u1, u2=u2, use_corr=True)
        print(f"  {'Linear wing baseline (deg=1)':38s}: lam={rt_lin['lam']:+6.2f} (dlam={rt_lin['lam']-r0['lam']:+6.2f} deg), amp={rt_lin['amp']:.2f}, dchi2_det={rt_lin['dchi2_det']:5.1f}")

    # 4. Classical RM RV Anomaly Cross-Check on ccf_all and lsd_all
    print("\n=== 4. Independent Classical RM RV Anomaly Cross-Check ===")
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
                v_sub = vsini * (xc * cl - yc * sl) * 1000.0  # m/s
                # Classical RM: blocking v_sub shifts line centroid by - (sum wc * v_sub) / (1 - df)
                rm[i] = -scale * np.sum(wc * v_sub) / (1.0 - df_all[i])
            return rm + c0_rv + c1_rv * (dt_days * 24.0)
        def loss_rm(th):
            lam_d, sc, c0r, c1r = th
            if sc < 0.0 or sc > 3.0 or abs(lam_d) > 180.0: return 1e12
            return np.sum(((rvs - rm_model(lam_d, sc, c0r, c1r)) / sig_rv) ** 2)
        # Grid search lam
        best = (1e12, 0.0)
        best_r = (1e12, 180.0)
        for lg in np.arange(-180, 180, 5):
            r = minimize(lambda z: loss_rm([lg, z[0], z[1], z[2]]), [1.0, 0.0, 0.0], method="Nelder-Mead")
            if -90 <= lg <= 90 and r.fun < best[0]:
                best = (r.fun, lg, r.x)
            elif (lg < -90 or lg > 90) and r.fun < best_r[0]:
                best_r = (r.fun, lg, r.x)
        r_pro = minimize(loss_rm, [best[1], *best[2]], method="Nelder-Mead")
        r_ret = minimize(lambda th: loss_rm([th[0], th[1], th[2], th[3]]) if (th[0] < -90 or th[0] > 90) else 1e12,
                         [best_r[1], *best_r[2]], method="Nelder-Mead")
        # Null (linear baseline only)
        r_null = minimize(lambda z: np.sum(((rvs - (z[0] + z[1]*dt_days*24.0))/sig_rv)**2), [0.0, 0.0], method="Nelder-Mead")
        # Profile error on lam
        l_grid = np.linspace(r_pro.x[0] - 40, r_pro.x[0] + 40, 81)
        c_grid = [minimize(lambda z: loss_rm([lg, z[0], z[1], z[2]]), r_pro.x[1:], method="Nelder-Mead").fun for lg in l_grid]
        c_grid = np.array(c_grid) - r_pro.fun
        ok_1s = l_grid[c_grid <= 1.0]
        err_rm = 0.5 * (ok_1s.max() - ok_1s.min()) if len(ok_1s) > 1 else np.nan
        print(f"{key:10s}: Classical RM lam={r_pro.x[0]:+6.1f} +- {err_rm:4.1f} deg (scale={r_pro.x[1]:.2f}, OOT_sig={sig_rv:.1f} m/s) | "
              f"dchi2(det)={r_null.fun - r_pro.fun:5.1f}, dchi2(ret-pro)={r_ret.fun - r_pro.fun:5.1f}")

    print(f"\nDone in {time.time()-t0:.1f}s.")

if __name__ == "__main__":
    main()
