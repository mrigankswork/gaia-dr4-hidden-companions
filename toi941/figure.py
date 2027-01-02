"""draws TOI-941.png from the data files. Needs numpy, pandas, matplotlib and recheck.py"""
import os, io, contextlib, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); g = {'__file__': H+'/recheck.py'}
with contextlib.redirect_stdout(io.StringIO()): exec(open(H+'/recheck.py').read(), g)
t, y, s, P, Pb, Tb, T1, T2 = (g[k] for k in 't y s P Pb Tb T1 T2'.split()); X = np.c_[g['one'], g['wb'], -np.sin(2*np.pi*(t-T1)/P)]; _, b, C, j = g['best'](X)
BL, RD, IN, MU, GR = '#2a78d6', '#e34948', '#0b0b0b', '#898781', '#e1e0d9'; plt.rcParams.update({'font.family': 'Helvetica Neue', 'font.size': 10, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': '#52514e', 'xtick.color': MU, 'ytick.color': MU, 'axes.spines.top': False, 'axes.spines.right': False})
f, a = plt.subplots(2, 2, figsize=(11, 7.6), facecolor='#fcfcfb'); a = a.ravel()
for q in a: q.set_facecolor('#fcfcfb'); q.grid(color=GR, lw=.6); q.set_axisbelow(True)
x = np.linspace(-.5, .5, 300)
for q, T, per, k, o, lab in ((a[0], T1, P, 2, 1, 'Outer planet c: 50.584 days'), (a[1], Tb, Pb, 1, 2, 'Inner planet b: 8.515 days')):
    ph = ((t-T)/per+.5) % 1-.5; v = y-b[0]-b[o]*X[:, o]; q.plot(x*per, -b[k]*np.sin(2*np.pi*x), color=BL, lw=2); q.errorbar(ph*per, v, np.hypot(s, j), fmt='o', ms=6, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8); q.axvline(0, color=RD, lw=1.4, ls=(0, (4, 3))); q.set_title(lab, loc='left', color=IN, fontsize=12, weight='bold'); q.set_xlabel('Days from the crossing seen by TESS'); q.set_ylabel('Star velocity (m/s)'); q.text(.02*per, q.get_ylim()[1]*.93, 'crossing', color='#52514e', fontsize=9, va='top')
O = sorted(g['O'], key=lambda z: z[2]); pp = np.array([z[2] for z in O]); gg = np.array([z[0] for z in O]); k = (pp > 30) & (pp < 100); a[2].vlines(pp[k], 0, gg[k], color=MU, lw=2.2); m = np.argmax(gg); a[2].vlines(pp[m], 0, gg[m], color=BL, lw=4); a[2].text(pp[m]+1.5, gg[m], '50.584 days', color=IN, va='top', weight='bold'); a[2].set_title('Which period? HARPS picks one', loc='left', color=IN, fontsize=12, weight='bold'); a[2].set_xlabel('Periods that fit both crossings (days)'); a[2].set_ylabel('Support (log-likelihood gain)'); a[2].set_ylim(0, 58)
q = pd.read_csv(H+'/data/TOI-941_TESS_30min.csv')
for sec, T, c, l, d in ((5, T1, BL, 'December 2018', 0), (98, T2, RD, 'December 2025', -.012)):
    z = q[q.sector == sec]; u = (z.btjd+2457000-T)*24; w = abs(u) < 16; n = (w & (abs(u) > 5) & ~((u < -3) & (u > -8.5))); r = np.polyfit(u[n], z.flux[n], 1); a[3].plot(u[w], z.flux[w]/np.polyval(r, u[w])+d, 'o', ms=5, color=c, mec='#fcfcfb', mew=.6); a[3].text(15.8, 1.0022+d, l, color=IN, ha='right', fontsize=10)
a[3].set_ylim(.975, 1.0052); a[3].set_title('Both crossings of planet c in TESS', loc='left', color=IN, fontsize=12, weight='bold'); a[3].set_xlabel('Hours from mid-crossing (planet b crosses too, at about -6 and -3 h)'); a[3].set_ylabel('Brightness (second event shifted down)')
f.tight_layout(h_pad=2.2, w_pad=2.2); f.savefig(H+'/TOI-941.png', dpi=170)
