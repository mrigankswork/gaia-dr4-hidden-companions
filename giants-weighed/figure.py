"""draws giants.png from the data files. Needs numpy, pandas, matplotlib and recheck.py"""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from recheck import S, nights, base, curve, fit, D
BL, IN, MU, GR, RD = '#2a78d6', '#0b0b0b', '#898781', '#e1e0d9', '#e34948'
plt.rcParams.update({'font.family': 'Helvetica Neue', 'font.size': 10, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': '#52514e', 'xtick.color': MU, 'ytick.color': MU, 'axes.spines.top': False, 'axes.spines.right': False})
f = plt.figure(figsize=(13, 7.4), facecolor='#fcfcfb'); g = f.add_gridspec(2, 3, width_ratios=(1, 1, 1.25)); x = np.linspace(-.5, .5, 300)
Q = (('TOI-6409', '1.34 Jupiters, 1.5-day orbit'), ('TOI-6596', '0.37 Jupiters, 26-day orbit'), ('TOI-6440', '1.0 Jupiters, 3.8-day orbit'), ('TOI-4262', '0.78 Jupiters, 6.0-day orbit'))
for i, (k, l) in enumerate(Q):
    a = f.add_subplot(g[i//2, i % 2]); r = S.loc[k]; t, y, s = nights(k); Z = base(k, t); _, b, e, j = fit(np.c_[Z, curve(t, r.period, r.transit_bjd)], y, s); ph = ((t-r.transit_bjd)/r.period+.5) % 1-.5
    a.set_facecolor('#fcfcfb'); a.grid(color=GR, lw=.6); a.set_axisbelow(True); a.axvline(0, color=RD, lw=1.3, ls=(0, (4, 3))); a.plot(x, -b[-1]*np.sin(2*np.pi*x), color=BL, lw=2); a.errorbar(ph, y-Z@b[:-1], np.hypot(s, j), fmt='o', ms=6, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8)
    a.set_title(k+' b', loc='left', color=IN, fontsize=12, weight='bold', pad=20); a.text(0, 1.03, l, transform=a.transAxes, color='#52514e', fontsize=10); a.set_xlim(-.52, .52); a.set_ylabel('Star velocity (m/s)'); a.set_xlabel('Orbit, counted from the crossing (dashed)')
a = f.add_subplot(g[:, 2]); a.set_facecolor('#fcfcfb'); a.grid(color=GR, lw=.6); a.set_axisbelow(True); K = pd.read_csv(D+'known_planets.csv'); a.plot(K.mass_jupiters, K.radius_jupiters, 'o', ms=4, color='#c3c2b7', mec='none', alpha=.7)
W = {'TOI-6409': (1.34, 1.23, 1.45, 19.19, .93, (9, 6)), 'TOI-6596': (.374, .316, .441, 10.12, .55, (-9, -17)), 'TOI-6440': (.99, .80, 1.21, 10.82, .8, (11, -19)), 'TOI-4262': (.78, .65, .91, 11.36, .52, (-62, 12))}
for k, (m, lo, hi, R, eR, o) in W.items(): a.errorbar(m, R/11.21, eR/11.21, [[m-lo], [hi-m]], fmt='o', ms=9, color=BL, ecolor=BL, elinewidth=1.6, mec='#fcfcfb', mew=1.2, zorder=5); a.annotate(k+' b', (m, R/11.21), o, textcoords='offset points', color=IN, weight='bold', zorder=6, bbox=dict(fc='#fcfcfb', ec='none', alpha=.8, pad=1))
a.set_xscale('log'); a.set_xlim(.05, 13); a.set_xticks([.1, .3, 1, 3, 10]); a.set_xticklabels(['0.1', '0.3', '1', '3', '10']); a.set_ylim(.3, 2.3); a.set_xlabel('Weight (Jupiter = 1)'); a.set_ylabel('Radius (Jupiter = 1)'); a.set_title('Among planets already weighed', loc='left', color=IN, fontsize=12, weight='bold', pad=20); a.text(0, 1.014, 'Grey: NASA Exoplanet Archive. Radii of our four: TESS team', transform=a.transAxes, color='#52514e', fontsize=10)
f.tight_layout(h_pad=2, w_pad=2); f.savefig(os.path.dirname(os.path.abspath(__file__))+'/giants.png', dpi=160)
