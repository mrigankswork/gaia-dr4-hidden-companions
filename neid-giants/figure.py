"""draws neid-giants.png from the data files. Needs numpy, pandas, matplotlib and recheck.py"""
import os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from recheck import S, D, nights, base, curve, best
BL, IN, MU, GR, SE = '#2a78d6', '#0b0b0b', '#898781', '#e1e0d9', '#52514e'; W = pd.read_csv(D+'weights.csv').set_index('star')
plt.rcParams.update({'font.family': 'Helvetica Neue', 'font.size': 10, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': SE, 'xtick.color': MU, 'ytick.color': MU, 'axes.spines.top': False, 'axes.spines.right': False})
f, A = plt.subplots(3, 3, figsize=(12.6, 10.6), facecolor='#fcfcfb'); A = A.ravel(); x = np.linspace(-.5, .5, 300)
for a, star in zip(A, [s for g in ('strong', 'good', 'one check open') for s in S.index if S.status[s] == g]):
    r = S.loc[star]; t, y, s = nights(star); Z = base(t); _, b, j = best(np.c_[Z, curve(t, r.period, r.transit_bjd, r.oval, r.omega)], y, s); ph = ((t-r.transit_bjd)/r.period+.5) % 1-.5
    a.set_facecolor('#fcfcfb'); a.grid(color=GR, lw=.6); a.set_axisbelow(True); a.axvline(0, color=MU, lw=1.2, ls=(0, (4, 3))); a.plot(x, b[-1]*curve(r.transit_bjd+x*r.period, r.period, r.transit_bjd, r.oval, r.omega), color=BL, lw=2); a.errorbar(ph, y-Z@b[:-1], np.hypot(s, j), fmt='o', ms=6, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8)
    a.set_title(star+' b', loc='left', color=IN, fontsize=12.5, weight='bold', pad=20); a.text(0, 1.03, f'{W.jupiters[star]:.2g} Jupiters, {r.period:.2f}-day orbit'+(', '+r.status if r.status == 'one check open' else ''), transform=a.transAxes, color=SE, fontsize=9.5); a.set_xlim(-.53, .53); a.set_xticks([-.5, -.25, 0, .25, .5])
for i in (0, 3, 6): A[i].set_ylabel('Star speed (m/s)')
for i in (5, 6, 7): A[i].set_xlabel('Part of the orbit, from the crossing (dashed)')
a = A[8]; C = pd.read_csv(D+'controls.csv'); a.set_facecolor('#fcfcfb'); a.grid(color=GR, lw=.6); a.set_axisbelow(True); a.plot([1, 3000], [1, 3000], color=BL, lw=1.6); k = C.sig > 5; a.plot(C.published_ms[~k], C.ours_ms[~k], 'o', ms=4, color='#c3c2b7', mec='none'); C = C[k]; a.errorbar(C.published_ms, C.ours_ms, C.ours_error, C.published_error.fillna(0), fmt='o', ms=6, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.6); a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(2, 2000); a.set_ylim(2, 2000); a.set_xticks([3, 10, 30, 100, 300, 1000]); a.set_xticklabels(['3', '10', '30', '100', '300', '1000']); a.set_yticks([3, 10, 30, 100, 300, 1000]); a.set_yticklabels(['3', '10', '30', '100', '300', '1000']); a.minorticks_off()
a.set_title('Test on 71 known planets', loc='left', color=IN, fontsize=12.5, weight='bold', pad=20); a.text(0, 1.03, 'Black: 21 that we see clearly. Grey: too faint or too few nights', transform=a.transAxes, color=SE, fontsize=9.5); a.set_xlabel('Published swing (m/s)'); a.set_ylabel('Our swing (m/s)')
f.tight_layout(h_pad=2, w_pad=1.6); f.savefig(os.path.dirname(os.path.abspath(__file__))+'/neid-giants.png', dpi=150)
