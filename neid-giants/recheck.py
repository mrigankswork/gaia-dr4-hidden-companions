"""Giant planets weighed with NEID: every number in README.md from the files in data/. Needs numpy and pandas. About 20 seconds."""
import os, numpy as np, pandas as pd
D = os.path.dirname(os.path.abspath(__file__))+'/data/'; S = pd.read_csv(D+'planets.csv').set_index('star'); rng = np.random.default_rng(1); J = np.exp(np.arange(np.log(.4), np.log(3000), .22))
def nights(star, c='velocity_ms'):
    d = pd.read_csv(D+star+'.csv'); w = 1/d.error_ms**2; n = np.floor(d.bjd-.2); s = pd.DataFrame(dict(w=w, t=d.bjd*w, v=d[c]*w)).groupby(n).sum(); return (s.t/s.w).values, (s.v/s.w).values, np.hypot(s.w**-.5, .5).values
def curve(t, P, T0, e=0., w=0.):
    """speed curve of size 1 for a planet that crosses the star at T0"""
    if e == 0: return -np.sin(2*np.pi*(t-T0)/P)
    nu = np.pi/2-w; E0 = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); M = 2*np.pi*(t-T0)/P+E0-e*np.sin(E0); E = M+e*np.sin(M)
    for _ in range(30): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))+w)+e*np.cos(w)
def base(t):
    """a level; a slow drift when there are 9 nights or more over 60 days"""
    return np.c_[np.ones(len(t)), (t-t.mean())/365.25] if len(t) >= 9 and np.ptp(t) > 60 else np.ones((len(t), 1))
def scan(X, y, s):
    W = 1/(s[:, None]**2+J[None]**2); A = np.einsum('ij,ik,il->jkl', W, X, X); C = np.linalg.pinv(A); c = np.einsum('jkl,jl->jk', C, np.einsum('ij,ik,i->jk', W, X, y)); r = y[:, None]-X@c.T; L = -.5*(r*r*W-np.log(W)).sum(0); return L, c, np.sqrt(np.abs(C[:, -1, -1])), L-.5*np.linalg.slogdet(A)[1]
def best(X, y, s): L, c, _, _ = scan(X, y, s); i = np.argmax(L); return L[i], c[i], J[i]
def swing(X, y, s, n=4000):
    """draws of the swing with the extra scatter left free, which widens the error when there are few nights"""
    _, c, e, M = scan(X, y, s); p = np.exp(M-M.max()); k = rng.choice(len(J), n, p=p/p.sum()); return rng.normal(c[k, -1], e[k])
weight = lambda K, P, M, e: K*np.sqrt(1-e*e)*(P*86400/(2*np.pi*6.674e-11))**(1/3)*(M*1.989e30)**(2/3)/1.898e27
if __name__ == '__main__':
    R = []
    for star, r in S.iterrows():
        t, y, s = nights(star); Z = base(t); X = np.c_[Z, curve(t, r.period, r.transit_bjd, r.oval, r.omega)]; n = len(t); L0, L1 = best(Z, y, s), best(X, y, s); K = swing(X, y, s); m = weight(K, r.period, rng.normal(r.star_mass, r.star_mass_error, len(K)).clip(.3), r.oval); a = (r.star_mass*(r.period/365.25)**2)**(1/3)
        r0 = y-Z@L0[1]; hit = sum(best(X, Z@L0[1]+r0[k], s[k])[0]-best(Z, Z@L0[1]+r0[k], s[k])[0] >= L1[0]-L0[0] for k in (rng.permutation(n) for _ in range(300))); one = [best(X[k], y[k], s[k])[1][-1] for k in (np.arange(n) != i for i in range(n))]; f = best(np.c_[Z, np.sin(2*np.pi*(t-r.transit_bjd)/r.period), np.cos(2*np.pi*(t-r.transit_bjd)/r.period)], y, s)[1]; lag = np.arctan2(f[-1], -f[-2])/(2*np.pi)
        col = []
        for c, k in (('blue_ms', 1.4), ('red_ms', 1.4), ('bisector_ms', 2)): _, v, _ = nights(star, c); q = swing(X, v-np.median(v), s*k); col.append('%.0f +- %.0f' % (q.mean(), (np.percentile(q, 84)-np.percentile(q, 16))/2))
        q = lambda x: np.percentile(x, [16, 50, 84]); kl, km, kh = q(K); l, mm, h = q(m); print(f'[{r.status}] {star} b: {n} nights, P {r.period:.3f} d, swing {km:.0f} ({kl:.0f} to {kh:.0f}) m/s, weight {mm:.2f} ({l:.2f} to {h:.2f}) Jupiters, density {1.33*mm/(r.radius_earths/11.21)**3*.94:.2f} water, {r.teff*np.sqrt(r.star_radius*.00465/2/a):.0f} K' + (f', oval {r.oval:.2f}' if r.oval else ''))
        print(f'    scatter without planet {L0[2]:.0f}, with planet {L1[2]:.0f} m/s; free phase off by {lag:+.3f} of an orbit; shuffled nights as good: {hit} of 300; leaving out one night: {min(one):.0f} to {max(one):.0f} m/s; blue {col[0]}, red {col[1]}, line shape {col[2]} m/s'); R.append((star, mm, l, h))
    C = pd.read_csv(D+'controls.csv'); print(f'Controls: {len(C)} planets weighed before by others: median ratio ours/published {C.ratio.median():.3f}, {100*(C.z.abs() < 2).mean():.0f} % agree within 2 errors'); pd.DataFrame(R, columns=['star', 'jupiters', 'low', 'high']).round(3).to_csv(D+'weights.csv', index=False)
