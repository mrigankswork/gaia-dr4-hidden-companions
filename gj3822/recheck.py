"""Recomputes the main numbers from data/speeds.csv in about 10 seconds. Needs numpy and scipy.
Model: speeds = offset of each data set + star noise that comes back with the star's rotation and fades + one round orbit."""
import csv, numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
R = list(csv.DictReader(open('data/speeds.csv')))
t = np.array([float(r['bjd_minus_2400000']) for r in R]); v = np.array([float(r['speed_ms']) for r in R]); s = np.array([float(r['error_ms']) for r in R])
tel = np.array([r['telescope'] for r in R]); grp = np.array([r['data_set'] for r in R])
TAU = 2*np.pi

def model(use):
    T, V, S, H = t[use], v[use], s[use], tel[use] == 'HARPS'
    B = np.array([(grp[use] == g)*1. for g in sorted(set(grp[use]))]).T
    V = V - B@np.array([np.median(V[B[:, k] > 0]) for k in range(B.shape[1])]); D = T[:, None]-T[None]
    def nll(z, per):   # z: ln extra error HARPS, HARPS-N, ln size, ln fading time, rotation, ln roughness
        if not (-3 <= z[0] <= 2.5 and -3 <= z[1] <= 2.5 and 0 <= z[2] <= 3.2 and 2 <= z[3] <= 6.2 and 15 <= z[4] <= 23 and -2 <= z[5] <= 1.6): return 1e9, None
        K = np.exp(2*z[2]-D**2/2/np.exp(2*z[3])-np.sin(np.pi*D/z[4])**2/2/np.exp(2*z[5]))+400*B@B.T
        K[np.diag_indices(len(T))] += S**2+np.exp(2*np.where(H, z[0], z[1]))
        try: L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError: return 1e9, None
        A = np.array([f(TAU*(T-57000)/p) for p in per for f in (np.cos, np.sin)]).reshape(-1, len(T)).T
        X = solve_triangular(L, np.c_[V, A], lower=True); r, M = X[:, 0], X[:, 1:]; f = .5*r@r+np.log(np.diag(L)).sum(); th = C = None
        if len(per): C = np.linalg.inv(M.T@M); th = C@(M.T@r); f -= .5*th@(M.T@r)
        return f, (th, C)
    def fit(per, free=False):
        best = None
        for z0 in ([-.5, 0, 1.95, 3.45, 18.7, -.68], [-1.5, .1, 1.6, 3., 19., -1.05]):
            g = (lambda z: nll(z[:6], [np.exp(z[6])]+list(per[1:]))[0]) if free else (lambda z: nll(z, per)[0])
            m = minimize(g, z0+([np.log(per[0])] if free else []), method='Nelder-Mead', options=dict(maxiter=900, adaptive=True, fatol=3e-3, xatol=1e-3))
            if best is None or m.fun < best.fun: best = m
        per = [np.exp(best.x[6])]+list(per[1:]) if free else per
        return best.fun, per, nll(best.x[:6], per)[1], best.x
    return fit

def swing(th, C):
    k = np.hypot(*th[:2]); u = th[:2]/k; return k, np.sqrt(u@C[:2, :2]@u)

for name, use in (('both telescopes', tel != ''), ('HARPS alone', tel == 'HARPS'), ('HARPS-N alone', tel == 'HARPS-N')):
    fit = model(use); f0 = fit([])[0]; f1, per, (th, C), z = fit([632.], True); k, e = swing(th, C)
    print(f'{name}: {use.sum()} nights, best period {per[0]:.0f} days, swing {k:.1f} +- {e:.1f} m/s, gain over "no planet" {f0-f1:.1f}')
    if name == 'both telescopes':
        m = k/28.4329*(per[0]/365.25)**(1/3)*.58**(2/3)*317.83; print(f'   smallest weight {m:.0f} Earths for a star of 0.58 Suns (round orbit)')
        f2, _, (th2, C2), _ = fit([25.151]); k2, e2 = swing(th2, C2); f3, _, (th3, C3), _ = fit([25.151, 632.]); k3, e3 = swing(th3, C3)
        print(f'   the 25.15-day planet suggested in 2022: gain {f0-f2:.1f} alone, {f1-f3:.1f} next to the 632-day orbit, swing there {k3:.1f} +- {e3:.1f} m/s')
