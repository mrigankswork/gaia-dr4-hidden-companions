"""Recomputes the main numbers from data/ in about ten seconds. Needs numpy and scipy.
Model: speeds = offset of each data set + star-spot noise tied to the rotation seen by Kepler + round orbits. The noise is refitted with and without orbits."""
import csv, os, numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
os.chdir(os.path.dirname(os.path.abspath(__file__)))
TAU = 2*np.pi
for name, file, rot, periods, mass in (('JS 142', 'js142', 8.9, [76.3], .93), ('JS 196', 'js196', 9.4, [42.04, 113.8], .86)):
    R = list(csv.DictReader(open(f'data/{file}-speeds.csv')))
    for col, err, label in (('speed_ms', 'error_ms', 'observatory speeds'), ('speed_second_method_ms', 'error_second_method_ms', 'second method')):
        Q = [r for r in R if r[col] not in ('', 'nan')]
        t = np.array([float(r['bjd_minus_2400000']) for r in Q]); v = np.array([float(r[col]) for r in Q]); s = np.array([float(r[err]) for r in Q])
        g = np.array([r['data_set'] if col == 'speed_ms' else 'all' for r in Q]); B = np.array([(g == k)*1. for k in sorted(set(g))]).T; D = t[:, None]-t[None]; v = v-np.median(v)
        def nll(z, per, full=False):   # z: ln extra error, ln size, ln fading time, rotation, ln roughness, then ln periods
            if not (-3 < z[0] < 4.5 and -1 < z[1] < 5.5 and 1.5 < z[2] < 6 and abs(z[3]-rot) < .5 and -2 < z[4] < 1.6): return 1e9
            p = np.exp(z[5:5+len(per)])
            if len(per) and np.any(abs(p/np.array(per)-1) > .05): return 1e9
            K = np.exp(2*z[1]-D**2/2/np.exp(2*z[2])-np.sin(np.pi*D/z[3])**2/2/np.exp(2*z[4]))+1e6*B@B.T; K[np.diag_indices(len(t))] += s**2+np.exp(2*z[0])
            try: L = np.linalg.cholesky(K)
            except np.linalg.LinAlgError: return 1e9
            X = solve_triangular(L, np.column_stack([v]+[f(TAU*(t-57000)/q) for q in p for f in (np.cos, np.sin)]), lower=True); r, M = X[:, 0], X[:, 1:]
            f = .5*r@r+np.log(np.diag(L)).sum()
            if not len(per): return f
            C = np.linalg.inv(M.T@M); th = C@(M.T@r); return (p, th, C) if full else f-.5*th@(M.T@r)
        fit = lambda per: min((minimize(nll, np.r_[z0, np.log(per)] if len(per) else z0, (per,), method='Nelder-Mead', options=dict(maxiter=1500, adaptive=True, fatol=3e-3, xatol=1e-3)) for z0 in (np.array([.5, np.log(v.std()), 3., rot, -.6]), np.array([.5, 2.6, 3.6, rot, -.3]))), key=lambda m: m.fun)
        a, b = fit([]), fit(periods); p, th, C = nll(b.x, periods, True); out = []
        for j in range(len(p)):
            h = th[2*j:2*j+2]; k = np.hypot(*h); u = h/k; e = np.sqrt(u@C[2*j:2*j+2, 2*j:2*j+2]@u); out.append(f'{p[j]:.1f} days, swing {k:.1f} +- {e:.1f} m/s, at least {k/28.4329*(p[j]/365.25)**(1/3)*mass**(2/3):.2f} Jupiters')
        print(f'{name}, {label} ({len(t)} nights): gain {a.fun-b.fun:.1f} over spots only; '+'; '.join(out))
