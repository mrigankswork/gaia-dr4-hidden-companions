"""Giant planets weighed: every number in README.md from the files in data/. Needs numpy and pandas. A few seconds."""
import os, numpy as np, pandas as pd
from datetime import datetime, timedelta
D = os.path.dirname(os.path.abspath(__file__)) + '/data/'
S = pd.read_csv(D + 'planets.csv').set_index('star'); rng = np.random.default_rng(1)

def nights(star):
    """one weighted mean per night, and programme for stars with several programmes"""
    d = pd.read_csv(D + star + '.csv'); d['n'] = np.floor(d.bjd-.2); d['w'] = 1/d.error_ms**2
    for c in ('bjd', 'velocity_ms'): d[c+'_w'] = d[c]*d.w
    g = d.groupby('n')[['w', 'bjd_w', 'velocity_ms_w']].sum(); return (g.bjd_w/g.w).values, (g.velocity_ms_w/g.w).values, (g.w**-.5).values

def curve(t, P, T0, e=0., w=0.):
    """speed curve of size 1 for a planet that crosses the star at T0; negative-going at the crossing"""
    if e == 0: return -np.sin(2*np.pi*(t-T0)/P)
    nu = np.pi/2-w; E0 = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); M = 2*np.pi*(t-T0)/P+E0-e*np.sin(E0); E = M+e*np.sin(M)
    for _ in range(25): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))+w)+e*np.cos(w)

J = np.r_[.3:3:.3, 3:12:.7, 12:80:3, 80:400:25]
def fit(X, y, s):
    """best fit with extra scatter j; log-likelihood, values, errors, j"""
    best = None
    for j in J:
        w = 1/(s*s+j*j); C = np.linalg.pinv((X*w[:, None]).T@X); b = C@((X*w[:, None]).T@y); r = y-X@b; L = -.5*(r*r*w-np.log(w)).sum()
        if best is None or L > best[0]: best = (L, b, np.sqrt(np.diag(C)), j)
    return best

def spread(X, y, s, size=4000):
    """draws of the planet's swing with the extra scatter left free (this widens the error when there are few nights)"""
    g = []
    for j in np.exp(np.arange(np.log(.5), np.log(400), .12)):
        w = 1/(s*s+j*j); A = (X*w[:, None]).T@X; C = np.linalg.pinv(A); b = C@((X*w[:, None]).T@y); r = y-X@b
        g.append((-.5*(r*r*w-np.log(w)).sum()-.5*np.linalg.slogdet(A)[1], b[-1], C[-1, -1]**.5))
    g = np.array(g); p = np.exp(g[:, 0]-g[:, 0].max()); k = rng.choice(len(g), size, p=p/p.sum()); return rng.normal(g[k, 1], g[k, 2])

def weight(K, P, M, e=0.): return K*np.sqrt(1-e*e)*(P*86400/(2*np.pi*6.674e-11))**(1/3)*(M*1.989e30)**(2/3)/5.972e24

def base(star, t):
    """what is fitted besides the planet: a level; a slow drift when there are 10 nights or more"""
    return np.c_[np.ones(len(t)), (t-t.mean())/365.25] if len(t) >= 10 and np.ptp(t) > 30 else np.ones((len(t), 1))

if __name__ == '__main__':
    for star, r in S.iterrows():
        t, y, s = nights(star); Z = base(star, t); P, T0 = r.period, r.transit_bjd; n = len(t); e = w = 0.
        L0 = fit(Z, y, s)
        if star == 'TOI-2339': # clearly oval: take the best shape on a grid, then average over the grid
            G = [(fit(np.c_[Z, curve(t, P, T0, a, b)], y, s)+(a, b)) for a in np.r_[0:.75:.03] for b in np.arange(0, 6.28, .2)]; p = np.exp(np.array([g[0] for g in G])-max(g[0] for g in G)); p /= p.sum(); q = rng.choice(len(G), 4000, p=p)
            Ks = np.array([rng.normal(G[i][1][-1], G[i][2][-1]) for i in q]); es = np.array([G[i][4] for i in q]); best = max(G, key=lambda g: g[0]); e, w = best[4], best[5]
        L = fit(np.c_[Z, curve(t, P, T0, e, w)], y, s); K, dK = L[1][-1], L[2][-1]; es_ = np.full(4000, 0.)
        if star == 'TOI-2339': K, dK, es_ = np.median(Ks), np.std(Ks), es
        else: Ks = spread(np.c_[Z, curve(t, P, T0)], y, s); lo, K, hi = np.percentile(Ks, [16, 50, 84]); dK = (hi-lo)/2
        m = weight(Ks, P, rng.normal(r.star_mass, r.star_mass_error, 4000).clip(.3), es_); lo, mi, hi = np.percentile(m, [16, 50, 84]); rho = 5.513*m/r.radius_earths**3
        F = fit(np.c_[Z, np.sin(2*np.pi*(t-T0)/P), np.cos(2*np.pi*(t-T0)/P)], y, s)[1]; lag = np.arctan2(F[-1], -F[-2])/(2*np.pi)
        r0 = y-Z@L0[1]; X = np.c_[Z, curve(t, P, T0, e, w)]; N = 300; hit = sum(fit(X, Z@L0[1]+r0[k], s[k])[0]-fit(Z, Z@L0[1]+r0[k], s[k])[0] >= L[0]-L0[0] for k in (rng.permutation(n) for _ in range(N)))
        lv = [fit(X[k], y[k], s[k])[1][-1] for k in (np.arange(n) != i for i in range(n))]
        a = (r.star_mass*(P/365.25)**2)**(1/3); print(f'[{r.status}] {star} b: {n} nights, P {P:.4f} d, swing K = {K:.1f} +- {dK:.1f} m/s, weight {mi:.0f} ({lo:.0f} to {hi:.0f}) Earths = {mi/317.8:.2f} ({lo/317.8:.2f} to {hi/317.8:.2f}) Jupiters, density {np.median(rho):.2f} water, {a:.3f} AU, {r.teff*np.sqrt(r.star_radius*.00465/2/a):.0f} K')
        print(f'    scatter without planet {L0[3]:.0f}, with planet {L[3]:.0f} m/s; free phase: off by {lag:+.3f} of an orbit; gain {L[0]-L0[0]:.1f}; shuffled nights as good: {hit} of {N}; leaving out any one night: {min(lv):.0f} to {max(lv):.0f} m/s')
        if e: print(f'    oval shape {np.median(es):.2f} ({np.percentile(es,2.5):.2f} to {np.percentile(es,97.5):.2f}, 95%); round orbit would give {fit(np.c_[Z, curve(t,P,T0)], y, s)[1][-1]:.0f} m/s')
        d = pd.read_csv(D+star+'.csv')
        if 'blue_ms' in d:
            o = []
            for c in ('blue_ms', 'red_ms'):
                g = d.assign(w=1/d.error_ms**2, n=np.floor(d.bjd-.2)); g['v'] = g[c]*g.w; g = g.groupby('n')[['v', 'w']].sum(); q = fit(X, (g.v/g.w).values, s*1.4); o.append('%.0f +- %.0f' % (q[1][-1], q[2][-1]))
            print('    blue half of the spectrum %s, red half %s m/s' % tuple(o))
        k = int(np.ceil((2461408.5-T0)/P)); print('    next crossings (UTC, middle; +- %.0f min):' % (1440*np.hypot(r.transit_error, k*r.period_error)), ', '.join((datetime(2000, 1, 1, 12)+timedelta(days=float(T0+(k+i)*P-2451545))).strftime('%d %b %Y %H:%M') for i in range(3)))
