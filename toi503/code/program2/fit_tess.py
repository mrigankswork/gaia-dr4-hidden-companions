import glob
import os
import numpy as np
from scipy.optimize import minimize
import batman

TESS_GLOB = "./astra/tess*.npz"
OUT_DIR = "./check-503"
T0_SUB = 2458506.76256
P_SUB = 3.67718
T_KPF = 2460716.87

def find_initial_ephem():
    files = sorted(glob.glob(TESS_GLOB))
    t_list, y_list = [], []
    for f in files:
        d = np.load(f)
        t, y = d["t"].astype(np.float64), d["y"].astype(np.float64)
        ok = np.isfinite(t) & np.isfinite(y)
        t, y = t[ok], y[ok]
        y = y / np.median(y)
        t_list.append(t); y_list.append(y)
    t_all = np.concatenate(t_list)
    y_all = np.concatenate(y_list)
    # Coarse grid search for P around 3.67718 +- 0.0010
    p_grid = np.linspace(3.6765, 3.6780, 3001)
    scores = np.zeros_like(p_grid)
    for i, p in enumerate(p_grid):
        ph = ((t_all - T0_SUB + 0.5*p) % p) - 0.5*p
        in_t = np.abs(ph) < 0.03
        scores[i] = np.mean(y_all[in_t])
    best_p = p_grid[np.argmin(scores)]
    print(f"Coarse period search: best P = {best_p:.7f} d (mean in-transit flux = {scores.min():.6f})")
    return T0_SUB, best_p

def load_tess_segments(t0_init, p_init):
    files = sorted(glob.glob(TESS_GLOB))
    segments = []
    for f in files:
        d = np.load(f)
        t = d["t"].astype(np.float64)
        y = d["y"].astype(np.float64)
        e = d["e"].astype(np.float64)
        crowd = float(d["crowd"])
        ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0)
        t, y, e = t[ok], y[ok], e[ok]
        n_min = int(np.floor((t.min() - t0_init) / p_init)) - 1
        n_max = int(np.ceil((t.max() - t0_init) / p_init)) + 1
        for n in range(n_min, n_max + 1):
            tc = t0_init + n * p_init
            m = np.abs(t - tc) < 0.20
            if m.sum() < 60:
                continue
            tm, ym, em = t[m], y[m], e[m]
            oot = np.abs(tm - tc) > 0.055
            if (tm < tc - 0.055).sum() < 15 or (tm > tc + 0.055).sum() < 15:
                continue
            # Also require good coverage inside transit
            if (np.abs(tm - tc) < 0.035).sum() < 20:
                continue
            med = np.median(ym[oot])
            mad = 1.4826 * np.median(np.abs(ym[oot] - med))
            good = (np.abs(ym - med) < 6 * max(mad, 0.0008)) | (np.abs(tm - tc) <= 0.055)
            tm, ym, em = tm[good], ym[good], em[good]
            oot = np.abs(tm - tc) > 0.055
            dt = tm - tc
            coef = np.polyfit(dt[oot], ym[oot], 2)
            base = np.polyval(coef, dt)
            yn = ym / base
            en = em / base
            rms = np.std(yn[oot])
            segments.append({
                "epoch": n,
                "tc_init": tc,
                "sector": os.path.basename(f).split("-")[1],
                "t": tm, "y": yn, "e": np.full_like(en, rms),
                "rms": rms, "crowd": crowd,
            })
    return segments

def eval_batman(t, t0, per, rp, a, inc_deg, u1, u2):
    params = batman.TransitParams()
    params.t0 = t0
    params.per = per
    params.rp = rp
    params.a = a
    params.inc = inc_deg
    params.ecc = 0.0
    params.w = 90.0
    params.u = [u1, u2]
    params.limb_dark = "quadratic"
    m = batman.TransitModel(params, t, supersample_factor=3, exp_time=2.0/1440.0)
    return m.light_curve(params)

def main():
    t0_0, p_0 = find_initial_ephem()
    segs = load_tess_segments(t0_0, p_0)
    print(f"Loaded {len(segs)} complete TESS transits across 7 sectors.")
    epochs = np.array([s["epoch"] for s in segs])
    n_ref = int(np.round(np.mean(epochs)))
    t0_ref_init = t0_0 + n_ref * p_0

    t_all = np.concatenate([s["t"] for s in segs])
    y_all = np.concatenate([s["y"] for s in segs])
    e_all = np.concatenate([s["e"] for s in segs])

    def make_nll(use_ar_prior=False):
        def nll(theta):
            dt0, dper_ms, rp, a, b, u1, u2 = theta
            t0 = t0_ref_init + dt0
            per = p_0 + dper_ms * 1e-4
            if abs(dt0) > 0.05 or abs(dper_ms) > 5.0:
                return 1e12
            if rp <= 0.03 or rp >= 0.25 or a <= 4.5 or a >= 11.0 or b <= 0.8 or b >= 1.15:
                return 1e12
            cosi = b / a
            if cosi >= 1.0 or cosi <= 0.0:
                return 1e12
            inc_deg = np.degrees(np.arccos(cosi))
            if u1 < 0 or u2 < -0.5 or (u1 + u2) > 1.0 or (u1 + 2*u2) < 0:
                return 1e12
            mod = eval_batman(t_all, t0, per, rp, a, inc_deg, u1, u2)
            chi2 = np.sum(((y_all - mod) / e_all) ** 2)
            chi2 += ((u1 - 0.146) / 0.050) ** 2 + ((u2 - 0.333) / 0.049) ** 2
            if use_ar_prior:
                chi2 += ((a - 7.22) / 0.22) ** 2
            return 0.5 * chi2
        return nll

    x0 = [0.0, 0.0, 0.080, 7.22, 0.970, 0.146, 0.333]
    res_free = minimize(make_nll(False), x0, method="Nelder-Mead", options={"maxiter": 8000, "xatol": 1e-7, "fatol": 1e-6})
    res_free = minimize(make_nll(False), res_free.x, method="BFGS")
    res_prior = minimize(make_nll(True), res_free.x, method="Nelder-Mead", options={"maxiter": 8000, "xatol": 1e-7, "fatol": 1e-6})
    res_prior = minimize(make_nll(True), res_prior.x, method="BFGS")

    for label, res in [("TESS free a/R*", res_free), ("TESS + a/R* prior (7.22+-0.22)", res_prior)]:
        dt0, dper_ms, rp, a, b, u1, u2 = res.x
        t0 = t0_ref_init + dt0
        per = p_0 + dper_ms * 1e-4
        inc = np.degrees(np.arccos(b / a))
        eps = np.array([1e-5, 1e-4, 5e-4, 5e-3, 5e-4, 2e-3, 2e-3])
        fn = make_nll("prior" in label)
        H = np.zeros((7, 7))
        f0 = fn(res.x)
        for i in range(7):
            for j in range(i, 7):
                ei = np.zeros(7); ei[i] = eps[i]
                ej = np.zeros(7); ej[j] = eps[j]
                if i == j:
                    H[i, i] = (fn(res.x + ei) - 2*f0 + fn(res.x - ei)) / (eps[i]**2)
                else:
                    H[i, j] = (fn(res.x + ei + ej) - fn(res.x + ei - ej) - fn(res.x - ei + ej) + fn(res.x - ei - ej)) / (4*eps[i]*eps[j])
                    H[j, i] = H[i, j]
        cov = np.linalg.inv(H)
        J = np.diag([1.0, 1e-4, 1.0, 1.0, 1.0, 1.0, 1.0])
        cov = J @ cov @ J
        err = np.sqrt(np.maximum(np.diag(cov), 0))
        n_kpf = int(np.round((T_KPF - t0) / per))
        t_kpf = t0 + n_kpf * per
        sig_tkpf = np.sqrt(cov[0,0] + (n_kpf**2)*cov[1,1] + 2*n_kpf*cov[0,1])
        sin_arg = np.sqrt((1 + rp)**2 - b**2) / (a * np.sin(np.radians(inc)))
        t14 = (per / np.pi) * np.arcsin(sin_arg)
        depth = 1.0 - eval_batman(np.array([t0]), t0, per, rp, a, inc, u1, u2)[0]
        print(f"\n=== {label} ===")
        print(f"  chi2/dof = {2*f0:.1f} / {len(t_all)-7} = {2*f0/(len(t_all)-7):.4f}")
        print(f"  T0_ref (BJD) = {t0:.6f} +- {err[0]:.6f}")
        print(f"  Period (d)   = {per:.8f} +- {err[1]:.8f}")
        print(f"  Rp/R*        = {rp:.4f} +- {err[2]:.4f}")
        print(f"  a/R*         = {a:.3f} +- {err[3]:.3f}")
        print(f"  b            = {b:.4f} +- {err[4]:.4f}")
        print(f"  inc (deg)    = {inc:.3f}")
        print(f"  u1, u2       = {u1:.3f}+-{err[5]:.3f}, {u2:.3f}+-{err[6]:.3f}")
        print(f"  T14 (d/hr)   = {t14:.5f} d ({t14*24:.3f} hr), depth = {depth*1e6:.0f} ppm")
        print(f"  T_mid (KPF 2025-02-10, dE={n_kpf}) = {t_kpf:.6f} +- {sig_tkpf:.6f} d (+-{sig_tkpf*1440:.2f} min)")

    # Individual transit timing check
    dt0, dper_ms, rp, a, b, u1, u2 = res_prior.x
    t0 = t0_ref_init + dt0
    per = p_0 + dper_ms * 1e-4
    inc = np.degrees(np.arccos(b / a))
    tcs, tc_errs, ep_list, sec_list = [], [], [], []
    for s in segs:
        tc_pred = t0 + (s["epoch"] - n_ref) * per
        def fn_tc(dt_arr):
            mod = eval_batman(s["t"], tc_pred + dt_arr[0], per, rp, a, inc, u1, u2)
            dt = s["t"] - tc_pred
            A = np.column_stack([mod, mod * dt])
            w = 1.0 / (s["e"] ** 2)
            c = np.linalg.lstsq(A * np.sqrt(w)[:, None], s["y"] * np.sqrt(w), rcond=None)[0]
            res_y = s["y"] - A @ c
            return 0.5 * np.sum((res_y / s["e"]) ** 2)
        r = minimize(fn_tc, [0.0], method="Nelder-Mead", options={"xatol": 1e-6})
        dt_hat = r.x[0]
        h = 2e-4
        d2 = (fn_tc([dt_hat + h]) - 2*fn_tc([dt_hat]) + fn_tc([dt_hat - h])) / (h**2)
        sig = 1.0 / np.sqrt(max(d2, 1.0))
        tcs.append(tc_pred + dt_hat)
        tc_errs.append(sig)
        ep_list.append(s["epoch"] - n_ref)
        sec_list.append(s["sector"])
    tcs = np.array(tcs); tc_errs = np.array(tc_errs); ep_list = np.array(ep_list)
    W = np.diag(1.0 / tc_errs**2)
    X = np.column_stack([np.ones_like(ep_list), ep_list])
    cov_lin = np.linalg.inv(X.T @ W @ X)
    beta = cov_lin @ (X.T @ W @ tcs)
    resid = tcs - X @ beta
    chi2_lin = np.sum((resid / tc_errs)**2)
    dof_lin = len(tcs) - 2
    scale = np.sqrt(max(chi2_lin / dof_lin, 1.0))
    cov_lin_inf = cov_lin * (scale**2)
    n_kpf = int(np.round((T_KPF - beta[0]) / beta[1]))
    tkpf_lin = beta[0] + n_kpf * beta[1]
    sig_tkpf_lin = np.sqrt(cov_lin_inf[0,0] + (n_kpf**2)*cov_lin_inf[1,1] + 2*n_kpf*cov_lin_inf[0,1])
    print("\n=== Individual transit times linear fit (TTV/red-noise check) ===")
    print(f"  N_transits = {len(tcs)}, chi2/dof = {chi2_lin:.1f}/{dof_lin} = {chi2_lin/dof_lin:.2f}, RMS O-C = {np.std(resid)*1440:.2f} min")
    print(f"  T0_ref = {beta[0]:.6f} +- {np.sqrt(cov_lin_inf[0,0]):.6f}")
    print(f"  Period = {beta[1]:.8f} +- {np.sqrt(cov_lin_inf[1,1]):.8f}")
    print(f"  T_mid (KPF 2025-02-10) = {tkpf_lin:.6f} +- {sig_tkpf_lin:.6f} d (+-{sig_tkpf_lin*1440:.2f} min)")
    # Check quadratic term
    Xq = np.column_stack([np.ones_like(ep_list), ep_list, 0.5 * ep_list**2])
    cov_q = np.linalg.inv(Xq.T @ W @ Xq)
    bq = cov_q @ (Xq.T @ W @ tcs)
    resid_q = tcs - Xq @ bq
    chi2_q = np.sum((resid_q / tc_errs)**2)
    print(f"  Quadratic dP/dE = {bq[2]:.3e} +- {np.sqrt(cov_q[2,2])*scale:.3e} d/epoch (dchi2 = {chi2_lin - chi2_q:.2f})")

    # Also check sector-by-sector O-C
    for sec in sorted(set(sec_list)):
        idx = [i for i, s in enumerate(sec_list) if s == sec]
        print(f"  {sec}: N={len(idx):2d}, mean O-C = {np.mean(resid[idx])*1440:+.2f} +- {np.std(resid[idx])/np.sqrt(len(idx))*1440:.2f} min")

    np.savez(os.path.join(OUT_DIR, "tess_ephem.npz"),
             t0_ref=beta[0], per=beta[1], cov_ephem=cov_lin_inf,
             tkpf=tkpf_lin, sig_tkpf=sig_tkpf_lin,
             params_free=res_free.x, params_prior=res_prior.x,
             t0_ref_init=t0_ref_init, p_0=p_0,
             ep_list=ep_list, tcs=tcs, tc_errs=tc_errs, resid=resid)

if __name__ == "__main__":
    main()
