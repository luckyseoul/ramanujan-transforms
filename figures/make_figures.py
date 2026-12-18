"""Gain per kept term at the common minimizing start for 0 < z <= 1/2."""
import sys
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpmath import mp, mpf

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'scripts'))
from common5 import A, G, Ssum, levels, mB

mp.dps = 1500
Ns = list(range(1, 31))
cols = {2: '#103449', 3: '#8A5A00', 4: '#006862'}
names = {2: 'Signature 2 (sup 64)', 3: 'Signature 3 (sup 11,664)', 4: 'Signature 4 (sup 256)'}
lower = {2: '23.162194457901112', 3: '1785.502367103527961', 4: '85.124220309824571'}
x = (2 - mp.sqrt(2))/4
a = mpf(1)/3 - x/2
b = mpf(1)
fig, ax = plt.subplots(figsize=(7.5, 4.2), dpi=150)
for r in (2, 3, 4):
    m, B = mB(r)
    lv = levels(r, x, a, b, 1)
    S = Ssum(r, x, a, b)
    top = mpf(B)**(m-1)
    gains = [G(r, lv, S, 0, N) for N in Ns]
    if not mpf(lower[r]) < gains[0] < mpf(lower[r]) + mpf('1e-15'):
        raise ArithmeticError(f'unexpected minimum in signature {r}')
    g = [float(gain/top) for gain in gains]
    lim = [float(A(r, N)**(mpf(1)/N)/top) for N in Ns]
    if not all(a_ < b_ for a_, b_ in zip(g, g[1:])) or not all(
            y < y_lim < 1 for y, y_lim in zip(g, lim)):
        raise ArithmeticError(f'gain comparison failed in signature {r}')
    ax.plot(Ns, g, 'o-', ms=3, color=cols[r], label=names[r])
    ax.plot(Ns, lim, '--', lw=1, color=cols[r])
    print(r, 'G_{0,1}=%.10f' % float(gains[0]), 'G_{0,30}/sup=%.4f' % g[-1])
ax.axhline(1, color='#B8CFD3', lw=1)
ax.set_xlabel('Terms kept after one transformation, $N$')
ax.set_ylabel('Gain per kept term / supremum')
ax.set_title('Gain at the common worst case for $0<z\\leq 1/2$  ($x\\approx 0.14645$, $a/b\\approx 0.26011$)',
             fontsize=10, color='#103449')
ax.text(30, 0.305, 'Dashed curves show the limit as $k$ increases, divided by the supremum.',
        ha='right', fontsize=8, color='#496779')
ax.legend(loc='lower right', fontsize=8, frameon=False, ncol=3)
ax.set_ylim(0, 1.05)
ax.set_xticks([1, 5, 10, 15, 20, 25, 30])
for spine in ('top', 'right'):
    ax.spines[spine].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(here, 'gain_per_term.png'))
