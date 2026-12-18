"""Extra README figures, all computed from the formulas checked in scripts/:
  gain_map.png      first gain C_r(x, a/b) over the admissible region, relative to its minimum C*_r
  formulas.png      the infimum of the gain for each of the 25 known formulas (series.csv), against C*_r and the supremum
  pi_digits.png     correct digits of pi from Ramanujan's 1103 + 26390n series after k transformations, keeping N terms
Run from anywhere: python3 figures/make_more_figures.py (needs mpmath, matplotlib)."""
import os, sys, csv
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sd = os.path.join(here, '..', 'scripts')
sys.path.insert(0, sd)
with open(os.path.join(sd, 'd1_numeric.py'), encoding='utf-8') as source:
    exec(source.read().split('fails = 0')[0])
from mpmath import mp, mpf, sqrt, log10
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
NAVY, TEAL, GOLD, SLATE, LIGHT = '#103449', '#006862', '#8A5A00', '#496779', '#B8CFD3'
cols = {2: NAVY, 4: TEAL, 3: GOLD}
CSTAR = {2: 23.162194457901112, 3: 1785.502367103527961, 4: 85.124220309824571}
SUP = {2: 64, 3: 11664, 4: 256}
cmap = LinearSegmentedColormap.from_list('house', ['#103449', '#006862', '#7FB6B0', '#EEF4F4'])

def tidy(ax):
    for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)

# 1. gain map
mp.dps = 40
cap = (2 - sqrt(2))/4
end_x, end_w = float(cap), float(W(cap))
fig, axs = plt.subplots(1, 3, figsize=(11, 3.75), dpi=160, sharey=True)
nx, nw = 100, 100
VNORM = Normalize(vmin=1, vmax=1.6)
for ax, r in zip(axs, (2, 4, 3)):
    m, _ = mB(r)
    X, Wg, V = [], [], []
    for i in range(nx):
        x = cap*(i+1)/nx
        d = parts(r, x)
        lo = x if m == 2 else mpf(0); hi = W(x)
        rowx, roww, rowv = [], [], []
        for k in range(nw):
            w = lo+(hi-lo)*k/(nw-1)
            Cv = d['J']/d['al']*(w+d['p'])/(w+d['y'])*(1+d['I']*(w+d['e'])/(d['T']*(w+d['q'])))
            rowx.append(float(x)); roww.append(float(w)); rowv.append(float(Cv)/CSTAR[r])
        X.append(rowx); Wg.append(roww); V.append(rowv)
    vmin = min(min(v) for v in V); vmax = max(max(v) for v in V)
    if abs(vmin - 1) > 1e-12 or abs(V[-1][-1] - 1) > 1e-12 or vmax > VNORM.vmax:
        raise ArithmeticError(f'bad gain map bounds in signature {r}')
    print(f'signature {r}: gain/C* ranges over [{vmin:.6f}, {vmax:.4f}]')
    pc = ax.pcolormesh(X, Wg, V, cmap=cmap, norm=VNORM, shading='gouraud')
    ax.contour(X, Wg, V, levels=[1.01, 1.05, 1.1, 1.2, 1.3], colors='white', linewidths=0.6, alpha=0.8)
    xs = [cap*k/200 for k in range(1, 201)]
    om = [float(omega(r, x)) for x in xs]
    ax.plot([float(x) for x, o in zip(xs, om) if o < W(x)], [o for x, o in zip(xs, om) if o < W(x)], color='white', lw=1.4, ls='--')
    ax.plot([end_x], [end_w], 'o', color='white', mec=NAVY, ms=6, zorder=5)
    ax.annotate('shared corner', (end_x, end_w), xytext=(0.078, 0.327),
                fontsize=7.5, color=NAVY, ha='center',
                arrowprops=dict(arrowstyle='-', color=NAVY, lw=0.8))
    ax.set_title(f'Signature {r}     C* ≈ {CSTAR[r]:,.3f}', fontsize=9.5,
                 color=cols[r], fontweight='bold')
    ax.set_xlabel('x')
    ax.set_xlim(0, end_x*1.04)
    ax.set_ylim(0, 0.36)
    ax.set_xticks([0, 0.05, 1/9, end_x])
    ax.set_xticklabels(['0', '0.05', '1/9', '0.14645'], fontsize=8.5)
    tidy(ax)
axs[0].set_ylabel('Weight a/b')
cb = fig.colorbar(pc, ax=axs, shrink=0.85, pad=0.015)
cb.set_label('First gain / minimum', fontsize=8.5)
fig.suptitle('First gain relative to its minimum    •    Dashed curves trace the interior minima    •    Contours at +1%, 5%, 10%, 20%, 30%',
             fontsize=9, color=SLATE, x=0.46)
plt.savefig(os.path.join(here, 'gain_map.png'), bbox_inches='tight'); plt.close(fig)
print('gain_map: minimum ratio checks passed')

# 2. the 25 formulas
with open(os.path.join(here, '..', 'series.csv'), encoding='utf-8', newline='') as csvfile:
    rows = list(csv.DictReader(csvfile))
fig, ax = plt.subplots(figsize=(8.5, 4.2), dpi=160)
for r in (2, 3, 4):
    rr = [(int(d['row']), float(d['infimum_lower']), d['gain_as_k_increases']) for d in rows if int(d['signature']) == r]
    for kind, mk in (('increasing', 'o'), ('one drop then increasing', 's'), ('decreasing', 'v')):
        pts = [(a, b) for a, b, c in rr if c == kind]
        if pts:
            ax.plot([a for a, _ in pts], [b for _, b in pts], mk, color=cols[r], ms=6, mfc=cols[r] if kind == 'increasing' else 'white', mew=1.4)
    lo_, hi_ = min(a for a, _, _ in rr)-0.5, max(a for a, _, _ in rr)+0.5
    ax.hlines([CSTAR[r]], lo_, hi_, color=cols[r], lw=1, ls=':')
    ax.hlines([SUP[r]], lo_, hi_, color=cols[r], lw=1)
    ax.text((lo_+hi_)/2, SUP[r]*1.25, f'Signature {r}    sup {SUP[r]:,}', ha='center', fontsize=7.5, color=cols[r])
ax.set_yscale('log'); ax.set_ylim(10, 4e4); ax.set_xlabel('row of Milla and Chen, Table 1'); ax.set_ylabel('Infimum of gain per kept term')
ax.set_xticks(range(12, 37)); ax.tick_params(axis='x', labelsize=8)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker='o', ls='', color=SLATE, label='gain increases with k'),
     Line2D([], [], marker='s', ls='', color=SLATE, mfc='white', label='one drop, then increases'),
     Line2D([], [], marker='v', ls='', color=SLATE, mfc='white', label='decreases (alternating, cubic)'),
     Line2D([], [], color=SLATE, label='supremum'), Line2D([], [], color=SLATE, ls=':', label='minimum for admissible positive starts')]
ax.legend(handles=h, fontsize=7.2, frameon=False, loc='lower left', ncol=2)
row30, = [d for d in rows if int(d['row']) == 30]
val30 = float(row30['infimum_lower'])
ax.annotate(f'Row 30   ·   z = 1/2\n{val30:,.1f} > {CSTAR[3]:,.1f}', (30, val30),
            xytext=(25.2, 310), fontsize=8, color=GOLD,
            arrowprops=dict(arrowstyle='-', color=GOLD, lw=0.8, shrinkB=5))
ax.set_title('Gain per kept term for twenty-five formulas and the bounds for positive starts',
             fontsize=10, color=SLATE)
tidy(ax); plt.tight_layout(); plt.savefig(os.path.join(here, 'formulas.png')); plt.close(fig)
positive = []
if [int(d['row']) for d in rows] != list(range(12, 37)):
    raise ValueError('missing or misordered table rows')
for d in rows:
    r = int(d['signature'])
    z_, eta = Fr(d['z']), Fr(d['eta'])
    if float(d['infimum_upper']) >= SUP[r]:
        raise ArithmeticError(f"supremum exceeded at row {d['row']}")
    if z_ <= 0:
        continue
    lam = sqrt(1 - mpf(z_.numerator)/z_.denominator)
    x = (1 - lam)/2
    weight = lam * eta.numerator / eta.denominator
    lo = x if r != 3 else mpf(0)
    if not (z_ <= Fr(1, 2) and lo - mpf('1e-35') <= weight <= W(x)):
        raise ArithmeticError(f"outside the extended region at row {d['row']}")
    value = C20(r, x, weight)
    if not (mpf(d['infimum_lower']) < value < mpf(d['infimum_upper']) and
            value > CSTAR[r] and d['gain_as_k_increases'] == 'increasing'):
        raise ArithmeticError(f"first gain mismatch at row {d['row']}")
    positive.append(int(d['row']))
if len(positive) != 11 or 30 not in positive or Fr(row30['z']) != Fr(1, 2):
    raise ArithmeticError('the boundary row or count is incorrect')
print('formulas: all 11 positive rows, including row 30, exceed their extended minima')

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
