"""Minimizing weights from (22) through the endpoint x = (2 - sqrt(2))/4."""
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
sd = os.path.join(here, '..', 'scripts')
sys.path.insert(0, sd)
with open(os.path.join(sd, 'd1_numeric.py'), encoding='utf-8') as source:
    exec(source.read().split('fails = 0')[0])

mp.dps = 40
cap = (2 - sqrt(2)) / 4
cols = {2: '#103449', 4: '#006862', 3: '#8A5A00'}
slate = '#496779'
fig, ax = plt.subplots(figsize=(7, 3.9), dpi=170)
tau0 = {2: '0.0154', 4: '0.023', 3: '0.0773'}
tau = {r: findroot(lambda x: omega(r, x) - W(x), mpf(tau0[r])) for r in cols}
if not 0 < tau[2] < tau[4] < tau[3] < mpf(1)/9 < cap:
    raise ArithmeticError('crossing order')
ax.plot([0, float(cap)], [1/3, float(W(cap))], color='#B8CFD3', lw=5,
        solid_capstyle='butt', zorder=1)
ax.text(0.051, 0.362, 'Weight limit $W(X)$', color=slate, fontsize=8.5)
for r in (2, 4, 3):
    # Include the exact crossing in both line segments so they join at the cap.
    xs = sorted([cap*k/400 for k in range(1, 401)] + [tau[r]])
    om = [omega(r, x) for x in xs]
    if not all(a < b for a, b in zip(om, om[1:])) or om[-1] <= W(cap):
        raise ArithmeticError(f'unexpected weight curve in signature {r}')
    ix = xs.index(tau[r])
    ax.plot([0]+xs, [0]+[min(o, W(x)) for o, x in zip(om, xs)],
            color=cols[r], lw=2, zorder=3)
    ax.plot(xs[ix:], om[ix:], '--', color=cols[r], lw=1.3, zorder=2)
    ax.plot([tau[r]], [W(tau[r])], 'o', color=cols[r], ms=4, zorder=4)
    ax.vlines(float(tau[r]), 0, float(W(tau[r])), color=cols[r], lw=0.75, ls=':')
    ax.text(float(cap)+0.002, float(om[-1]), f'Signature {r}', color=cols[r],
            fontsize=8.5, va='center', fontweight='bold')
ax.plot([float(cap)], [float(W(cap))], 'o', color='white', mec=cols[2], ms=5, zorder=5)
ax.text(float(cap)+0.002, float(W(cap)), 'All three', fontsize=8.5,
        va='center', color=cols[2], fontweight='bold')
ax.set_xlim(0, float(cap)+0.036)
ax.set_ylim(0, 1.36)
ax.set_xticks([0, 0.02, 0.04, 0.06, 0.08, 1/9, float(cap)])
ax.set_xticklabels(['0', '0.02', '0.04', '0.06', '0.08', '1/9', '0.14645'])
ax.set_xlabel('Upper limit on $x$  ($X$)')
ax.set_ylabel('Minimizing weight  $w$')
ax.text(0.003, 1.265, 'Solid curves obey the weight limit. Dashed curves show unrestricted minima.',
        fontsize=8, color=slate)
for sp_ in ('top', 'right'):
    ax.spines[sp_].set_visible(False)
plt.tight_layout()
plt.savefig(os.path.join(here, 'fig1_weights.png'))
print('saved fig1_weights.png')
