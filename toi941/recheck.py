"""TOI-941: check every number in README.md from the two data files. Needs numpy and pandas. About half a minute."""
import os, numpy as np, pandas as pd
D = os.path.dirname(os.path.abspath(__file__)) + '/data/'
h = pd.read_csv(D + 'TOI-941_HARPS.csv'); t, y, s = h.bjd.values, h.velocity_ms.values, h.error_ms.values
Pb, Tb = 8.5145626, 2459198.275288                 # inner planet, TESS
T1, T2 = 2458457.7475, 2461037.5381                # the two TESS crossings of the outer one (Zahorodnii; our fits agree within 0.008 d)
one = np.ones(len(t)); wb = -np.sin(2*np.pi*(t-Tb)/Pb)

def kep(P, Tc, e, w):
    """speed curve of size 1 for a planet that crosses the star at Tc"""
    nu = np.pi/2-w; E0 = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(nu/2)); M = 2*np.pi*(t-Tc)/P+E0-e*np.sin(E0); E = M+e*np.sin(M)
    for _ in range(25): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return np.cos(2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))+w)+e*np.cos(w)

def best(X, y=y, s=s):
    """best fit with extra scatter; returns log-likelihood, values, covariance, extra scatter"""
    def one_j(j):
        w = 1/(s*s+j*j); C = np.linalg.inv((X*w[:, None]).T@X); b = C@((X*w[:, None]).T@y); r = y-X@b
        return -.5*(r*r*w-np.log(w)).sum(), b, C, j
    return max((one_j(j) for j in np.r_[.3:3:.15, 3:12:.6, 12:60:3]), key=lambda q: q[0])

print('1. Speeds alone, no transit time given for the outer planet')
L0 = best(np.c_[one, wb])
grid = np.arange(20, 120, .05); pw = [best(np.c_[one, wb, np.sin(2*np.pi*t/P), np.cos(2*np.pi*t/P)])[0] for P in grid]
i = int(np.argmax(pw)); P0 = grid[i]; up = grid[np.array(pw) > pw[i]-.5]
L, b, C, j = best(np.c_[one, wb, np.sin(2*np.pi*(t-2459250)/P0), np.cos(2*np.pi*(t-2459250)/P0)])
A = np.hypot(b[2], b[3]); off = np.arctan2(b[3], -b[2])/(2*np.pi)*P0; Tc = 2459250+off   # speed = -K sin(2 pi (t-Tc)/P)
print('   period %.2f d (one error: %.2f to %.2f), size %.1f m/s, extra scatter %.1f m/s (with the inner planet alone: %.1f)' % (P0, up.min(), up.max(), A, j, L0[3]))
for T, nm in ((T1, 'December 2018'), (T2, 'December 2025')):
    k = round((T-Tc)/P0); print('   predicted crossing near %s: BJD %.1f, TESS saw %.2f (%.1f d apart, orbit number %d)' % (nm, Tc+k*P0, T, Tc+k*P0-T, k))

print('2. Every period that the two crossings allow, (T2-T1)/n, with the crossing time imposed')
O = []
for n in range(1, 86):
    P = (T2-T1)/n; q = [best(np.c_[one, wb, kep(P, T1, e, w)])[0]-.5*(e/.25)**2 for e in (0, .1, .2, .35, .5) for w in (np.arange(0, 6.2, .8) if e else [0])]; O.append((max(q)-L0[0], n, P))
O.sort(reverse=True)
for a in O[:5]: print('   n = %d: %.4f d, log-likelihood gain %.1f' % (a[1], a[2], a[0]))
print('   lead of the best value: factor %.0e' % np.exp(O[0][0]-O[1][0]))

print('3. Weights (circular orbits)')
P = (T2-T1)/51; X = np.c_[one, wb, -np.sin(2*np.pi*(t-T1)/P)]; L, b, C, j = best(X); e = np.sqrt(np.diag(C))
m = lambda K, P, M=1.03: K*(P*86400/(2*np.pi*6.674e-11))**(1/3)*(M*1.989e30)**(2/3)/5.972e24
print('   TOI-941 b: K = %.1f +- %.1f m/s, %.0f +- %.0f Earths' % (b[1], e[1], m(b[1], Pb), m(e[1], Pb)))
print('   TOI-941 c: K = %.1f +- %.1f m/s, %.0f Earths = %.2f Jupiters' % (b[2], e[2], m(b[2], P), m(b[2], P)/317.8))
for c in ('own_velocity_ms', 'own_blue_ms', 'own_red_ms'):
    k = h[c].notna().values; q = best(X[k], h[c].values[k], h.own_error_ms.values[k]); print('   %s, %d nights: b %.1f, c %.1f m/s' % (c, k.sum(), q[1][1], q[1][2]))
rng = np.random.default_rng(1); r = y-X[:, [0, 2]]@b[[0, 2]]; g = lambda v: best(X, v)[0]-best(X[:, [0, 2]], v)[0]; g0 = g(y)
print('   inner planet: shuffled nights that do as well: %d of 1000' % sum(g(X[:, [0, 2]]@b[[0, 2]]+rng.permutation(r)) >= g0 for _ in range(1000)))

print('4. TESS at the crossing times of a %.4f-day orbit' % P)
q = pd.read_csv(D + 'TOI-941_TESS_30min.csv')
for k in range(0, 52):
    T = T1-2457000+k*P
    for a, z in q.groupby('sector'):
        if z.btjd.min() < T < z.btjd.max():
            x = abs(z.btjd-T); u = z[x < .1].flux.median(); v = z[(x > .3) & (x < .9)].flux.median(); print('   orbit %d, sector %d: %d points, dip %.2f %%' % (k, a, (x < .1).sum(), 100*(v-u)))
print('5. Next crossings (middle, barycentric time TDB; length about 7.4 hours)')
for k in range(8, 13): print('   ', (pd.Timestamp('2000-01-01 12:00')+pd.Timedelta(days=T2+k*P-2451545)).strftime('%d %b %Y %H:%M'), 'BJD %.3f' % (T2+k*P))
