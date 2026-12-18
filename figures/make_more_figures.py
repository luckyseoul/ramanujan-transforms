"""Extra README figures, all computed from the formulas checked in scripts/:
  gain_map.png      first gain C_r(x, a/b) over the admissible region, relative to its minimum C*_r
  formulas.png      the infimum of the gain for each of the 25 known formulas (series.csv), against C*_r and the supremum
  pi_digits.png     correct digits of pi from Ramanujan's 1103 + 26390n series after k transformations, keeping N terms
Run from anywhere: python3 figures/make_more_figures.py (needs mpmath, matplotlib)."""
import os, sys, csv
here = os.path.dirname(os.path.abspath(__file__)); sd = os.path.join(here, '..', 'scripts')
sys.path.insert(0, sd); os.chdir(sd)
exec(open('d1_numeric.py').read().split('fails = 0')[0])
from mpmath import mp, mpf, sqrt, log10
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
NAVY, TEAL, GOLD, SLATE, LIGHT = '#103449', '#006862', '#8A5A00', '#496779', '#B8CFD3'
cols = {2: NAVY, 4: TEAL, 3: GOLD}
CSTAR = {2: 23.656616493089645, 3: 1976.307604772334477, 4: 88.472385948642275}
SUP = {2: 64, 3: 11664, 4: 256}
cmap = LinearSegmentedColormap.from_list('house', ['#103449', '#006862', '#7FB6B0', '#EEF4F4'])

def tidy(ax):
    for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)

# 1. gain map
mp.dps = 30
fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=160, sharey=True)
nx, nw = 90, 90
from matplotlib.colors import Normalize
VNORM = Normalize(vmin=1, vmax=1.45)
for ax, r in zip(axs, (2, 4, 3)):
    m, _ = mB(r)
    X, Wg, V = [], [], []
    for i in range(nx):
        x = mpf(1)/9*(i+1)/nx
        d = parts(r, x)
        lo = x if m == 2 else mpf(0); hi = W(x)
        rowx, roww, rowv = [], [], []
        for k in range(nw):
            w = lo+(hi-lo)*k/(nw-1)
            Cv = d['J']/d['al']*(w+d['p'])/(w+d['y'])*(1+d['I']*(w+d['e'])/(d['T']*(w+d['q'])))
            rowx.append(float(x)); roww.append(float(w)); rowv.append(float(Cv)/CSTAR[r])
        X.append(rowx); Wg.append(roww); V.append(rowv)
    vmin = min(min(v) for v in V); vmax = max(max(v) for v in V)
    assert vmin > 1-1e-9, (r, vmin)
    print(f'signature {r}: gain/C* ranges over [{vmin:.6f}, {vmax:.4f}]')
    pc = ax.pcolormesh(X, Wg, V, cmap=cmap, norm=VNORM, shading='gouraud')
    ax.contour(X, Wg, V, levels=[1.01, 1.05, 1.1, 1.2, 1.3], colors='white', linewidths=0.6, alpha=0.8)
    xs = [mpf(1)/9*k/200 for k in range(1, 201)]
    om = [float(omega(r, x)) for x in xs]
    ax.plot([float(x) for x, o in zip(xs, om) if o < W(x)], [o for x, o in zip(xs, om) if o < W(x)], color='white', lw=1.4, ls='--')
    ax.plot([1/9], [5/18], 'o', color='white', mec=NAVY, ms=7, zorder=5)
    ax.annotate('worst case\n(1/9, 5/18)', (1/9, 5/18), xytext=(0.052, 0.31), fontsize=7.5, color=NAVY,
                arrowprops=dict(arrowstyle='-', color=NAVY, lw=0.7))
    ax.set_title(f'Signature {r}:  C* = {CSTAR[r]:.4g}', fontsize=9.5, color=cols[r], fontweight='bold')
    ax.set_xlabel('x'); ax.set_xlim(0, 1/9*1.02); ax.set_ylim(0, 0.36)
    ax.set_xticks([0, 0.05, 1/9]); ax.set_xticklabels(['0', '0.05', '1/9']); tidy(ax)
axs[0].set_ylabel('weight a/b')
cb = fig.colorbar(pc, ax=axs, shrink=0.85, pad=0.015); cb.set_label('first gain / C*  (1 = worst case)', fontsize=8.5)
fig.suptitle('First gain over the admissible starts, relative to the worst case at (1/9, 5/18). Dashed: minimizing weight; thin lines: +1%, 5%, 10%, 20%, 30%', fontsize=9.5, color=SLATE, x=0.45)
plt.savefig(os.path.join(here, 'gain_map.png'), bbox_inches='tight'); plt.close(fig)
print('gain_map: minimum ratio checks passed')

# 2. the 25 formulas
rows = list(csv.DictReader(open(os.path.join(here, '..', 'series.csv'))))
fig, ax = plt.subplots(figsize=(8, 3.9), dpi=160)
for r in (2, 3, 4):
    rr = [(int(d['row']), float(d['infimum_lower']), d['gain_as_k_increases']) for d in rows if int(d['signature']) == r]
    for kind, mk in (('increasing', 'o'), ('one drop then increasing', 's'), ('decreasing', 'v')):
        pts = [(a, b) for a, b, c in rr if c == kind]
        if pts:
            ax.plot([a for a, _ in pts], [b for _, b in pts], mk, color=cols[r], ms=6, mfc=cols[r] if kind == 'increasing' else 'white', mew=1.4)
    lo_, hi_ = min(a for a, _, _ in rr)-0.5, max(a for a, _, _ in rr)+0.5
    ax.hlines([CSTAR[r]], lo_, hi_, color=cols[r], lw=1, ls=':')
    ax.hlines([SUP[r]], lo_, hi_, color=cols[r], lw=1)
    ax.text((lo_+hi_)/2, SUP[r]*1.25, f'signature {r}: sup {SUP[r]:,}', ha='center', fontsize=7.5, color=cols[r])
ax.set_yscale('log'); ax.set_ylim(10, 4e4); ax.set_xlabel('row of Milla and Chen, Table 1'); ax.set_ylabel('smallest gain per kept term')
from matplotlib.lines import Line2D
h = [Line2D([], [], marker='o', ls='', color=SLATE, label='gain increases with k'),
     Line2D([], [], marker='s', ls='', color=SLATE, mfc='white', label='one drop, then increases'),
     Line2D([], [], marker='v', ls='', color=SLATE, mfc='white', label='decreases (alternating, cubic)'),
     Line2D([], [], color=SLATE, label='supremum'), Line2D([], [], color=SLATE, ls=':', label='global minimum C*')]
ax.legend(handles=h, fontsize=7.2, frameon=False, loc='lower left', ncol=2)
ax.annotate('row 30: z = 1/2, outside the\nregion of Theorem 2 (x > 1/9)', (30, 1829.1), xytext=(25.2, 300), fontsize=7, color=GOLD,
            arrowprops=dict(arrowstyle='-', color=GOLD, lw=0.7))
ax.set_title('Twenty-five known formulas: smallest gain per kept term against the bounds', fontsize=9.5, color=SLATE)
tidy(ax); plt.tight_layout(); plt.savefig(os.path.join(here, 'formulas.png')); plt.close(fig)
for d in rows:
    r = int(d['signature']); v = float(d['infimum_lower'])
    from fractions import Fraction as Fr
    zz = Fr(d['z'])
    assert v < SUP[r], d['row']
    if 0 < zz <= Fr(32, 81): assert v >= CSTAR[r]-1e-9, d['row']   # inside x <= 1/9, where Theorem 2 applies
print('formulas: every row below its supremum; every row with 0 < z <= 32/81 above C*')

# 3. digits of pi from the 1103 series
mp.dps = 9000
r = 4; z = mpf(1)/99**4; x = (1-sqrt(1-z))/2; lam = 1-2*x
a, b = mpf(1103), mpf(26390)/lam
lv = levels(r, x, a, b, 7); S = Ssum(r, x, a, b)
fig, ax = plt.subplots(figsize=(7, 3.9), dpi=160)
for N, c in ((1, NAVY), (2, TEAL), (3, GOLD)):
    ks = list(range(0, 7 if N > 1 else 8))
    dg = [float(-log10(E(r, lv, S, k, N)*S)) for k in ks]
    ax.plot(ks, dg, 'o-', color=c, ms=4, label=f'{N} term{"s" if N > 1 else ""} kept')
    if N == 2: print('N=2 digits', [round(v, 1) for v in dg])
ax.set_yscale('log'); ax.set_xlabel('quadratic transformations applied, k'); ax.set_ylabel('correct digits of π')
ax.set_title("Ramanujan's 1103 + 26390n series: each transformation roughly doubles the digits per kept term", fontsize=9, color=SLATE)
ax.legend(frameon=False, fontsize=8); tidy(ax); plt.tight_layout(); plt.savefig(os.path.join(here, 'pi_digits.png')); plt.close(fig)
print('saved all')
