"""draws TOI-4103.png from the data files. Needs numpy, pandas, scipy, rebound, matplotlib and recheck.py"""
import io, contextlib, pathlib, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = pathlib.Path(__file__).parent; g = {'__file__': str(H/'recheck.py')}; out = io.StringIO()
with contextlib.redirect_stdout(out): exec(open(H/'recheck.py').read(), g)
(H/'output.txt').write_text(out.getvalue()); print(out.getvalue())
BL, RD, IN, MU, GR, SE = '#2a78d6', '#e34948', '#0b0b0b', '#898781', '#e1e0d9', '#52514e'
plt.rcParams.update({'font.family': 'Helvetica Neue', 'font.size': 10.5, 'axes.edgecolor': '#c3c2b7', 'axes.labelcolor': SE, 'xtick.color': MU, 'ytick.color': MU, 'axes.spines.top': False, 'axes.spines.right': False})
f, a = plt.subplots(2, 2, figsize=(12.6, 8.8), facecolor='#fcfcfb'); a = a.ravel()
def head(q, t, s): q.set_facecolor('#fcfcfb'); q.grid(color=GR, lw=.6); q.set_axisbelow(True); q.set_title(t, loc='left', color=IN, fontsize=13, weight='bold', pad=24); q.text(0, 1.025, s, transform=q.transAxes, color=SE, fontsize=10)
yr = lambda b: 2000+(np.asarray(b)-2451544.5)/365.25; mu, sd, x, t, y, s, wave, swing, r, REF, P1, T1 = (g['mu'], g['sd'], g['b3'].x, g['t'], g['y'], g['s'], g['wave'], g['swing'], g['r'], g['REF'], g['P1'], g['T1'])
q = mu+sd*x[:8]; e1 = x[9]**2+x[10]**2; w1 = np.arctan2(x[10], x[9]); tp = g['periastron'](P1, T1, e1, w1)
far = lambda T, q: swing(q[1], q[0], q[6], q[5], q[4])*wave(T, q[6], REF+q[7], q[5], r(q[2])); near = lambda T: x[8]*wave(T, P1, tp, e1, w1)
# A: the outer companion
T = np.linspace(2459900, 2461600, 900); yo = y-x[11]-near(t); off = np.median(yo-far(t, mu))
a[0].plot(yr(T), far(T, mu)+off, color=RD, lw=1.8, ls=(0, (5, 3)), label='Gaia alone, from the sky positions (not adjusted)'); a[0].plot(yr(T), far(T, q), color=BL, lw=2.2, label='Best orbit from all data'); a[0].errorbar(yr(t), yo, np.hypot(s, 8), fmt='o', ms=6.5, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8, label='NEID speeds, inner planet removed')
head(a[0], 'The hidden companion moves the star as Gaia says', 'Speed of the star along our line of sight'); a[0].set_ylabel('Metres per second'); a[0].legend(frameon=False, fontsize=9.5, loc='upper left', labelcolor=SE); a[0].set_xlim(2023, 2027.4); a[0].set_xticks(range(2023, 2028)); a[0].set_ylim(-470, 520)
# B: the inner planet
ph = lambda T: ((T-T1)/P1+.5) % 1-.5; X = T1+np.linspace(-.5, .5, 400)*P1; a[1].plot(np.linspace(-.5, .5, 400)*P1, near(X), color=BL, lw=2.2); a[1].errorbar(ph(t)*P1, y-x[11]-far(t, q), np.hypot(s, 8), fmt='o', ms=6.5, color=IN, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8); a[1].axvline(0, color=MU, lw=1.2, ls=(0, (4, 3))); a[1].text(.15, 225, 'planet crosses the star', color=SE, fontsize=9.5, va='center')
head(a[1], 'The inner planet: 2.4 Jupiters on an oval orbit', 'Same nights, companion removed, folded at 12.27 days'); a[1].set_xlabel('Days from the crossing'); a[1].set_ylabel('Metres per second'); a[1].set_ylim(-420, 260)
# C: transit times; the curve uses Gaia and speeds only
tr = g['tr']; n = tr.n.values; M = g['times'](*g['full'](g['b2'].x), 0., t1=2462000.); N = np.round((M-T1)/P1).astype(int); w = 1/tr.err_min.values; A = np.c_[np.ones(len(n)), n]; m = pd.Series(M, N)
c = np.linalg.lstsq(A*w[:, None], m.reindex(n).values*w, rcond=None)[0]; lin = lambda N: c[0]+c[1]*N; cc = np.linalg.lstsq(A*w[:, None], (tr.bjd.values-lin(n))*1440*w, rcond=None)[0]; fit = np.linalg.lstsq(A*w[:, None], ((tr.bjd.values-m.reindex(n).values)*1440)*w, rcond=None)[0]
k = N <= 130; a[2].axhline(0, color=MU, lw=1.2); a[2].plot(yr(M[k]), (M[k]-lin(N[k]))*1440, color=BL, lw=2.2, label='Expected from Gaia and speeds, no times used')
o = (tr.bjd.values-lin(n))*1440-A@fit
for sel, col, lab in ((n < -40, RD, '2019 to 2020: measured after the prediction'), (n >= -40, IN, '2021 to 2024')):
    a[2].errorbar(yr(tr.bjd[sel]), o[sel], tr.err_min[sel], fmt='o', ms=6, color=col, ecolor=MU, elinewidth=1, mec='#fcfcfb', mew=.8, label=lab)
head(a[2], 'Its gravity makes the crossings early and late', 'Minutes early (below) or late (above), 30 crossings seen by TESS'); a[2].set_ylabel('Minutes'); a[2].legend(frameon=False, fontsize=9.5, loc='upper left', labelcolor=SE); a[2].set_ylim(-4.6, 6.2); a[2].set_xlim(2019.4, 2026)
# D: five ways to weigh it
W = pd.read_csv(H/'data'/'weights_by_method.csv'); yy = np.arange(len(W))[::-1]; a[3].axvspan(12.9, 13.1, color=GR, lw=0); a[3].text(13.2, 4.72, '13: usual line between planet and brown dwarf', color=SE, fontsize=9)
for i, z in zip(yy, W.itertuples()): last = i == 0; a[3].errorbar(z.mass, i, xerr=[[z.mass-z.low], [z.high-z.mass]], fmt='o', ms=10 if last else 8, color=BL if last else IN, ecolor=BL if last else MU, elinewidth=3 if last else 2, mec='#fcfcfb', mew=1); a[3].text(z.high+.25, i, f'{z.mass:.1f}', va='center', color=IN, weight='bold' if last else 'normal'); a[3].text(9.9, i, z.method, ha='right', va='center', color=IN, weight='bold' if last else 'normal', fontsize=9.5)
a[3].set_yticks([]); a[3].spines['left'].set_visible(False); a[3].set_xlim(3.6, 19.6); a[3].set_ylim(-.6, 5); head(a[3], 'Every way to weigh the companion agrees', 'Weight in Jupiters with 68% range; the ways share some data'); a[3].grid(axis='y', visible=False); a[3].set_xticks(range(10, 20, 2)); a[3].set_xlabel('Jupiters')
f.tight_layout(h_pad=2.4, w_pad=2.4); f.savefig(H/'TOI-4103.png', dpi=165)
