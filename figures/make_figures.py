"""Figure: worst-case gain G_{0,N} at the extremal pair x = 1/9, a/b = 5/18, as a fraction of its supremum B^(m-1), for signatures 2, 3, 4."""
import sys, os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
from common5 import *
from mpmath import mp, mpf
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
mp.dps = 1500
Ns = list(range(1, 31))
cols = {2: '#103449', 3: '#8A5A00', 4: '#006862'}
names = {2: 'signature 2 (quadratic, sup 64)', 3: 'signature 3 (cubic, sup 11664)', 4: 'signature 4 (quadratic, sup 256)'}
plt.figure(figsize=(7, 4.2), dpi=150)
for r in (2, 3, 4):
    m, B = mB(r); x = mpf(1)/9; a = mpf(5)/18; b = mpf(1)
    lv = levels(r, x, a, b, 1); S = Ssum(r, x, a, b); top = mpf(B)**(m-1)
    g = [float(G(r, lv, S, 0, N)/top) for N in Ns]
    lim = [float(A(r, N)**(mpf(1)/N)/top) for N in Ns]
    plt.plot(Ns, g, 'o-', ms=3, color=cols[r], label=names[r])
    plt.plot(Ns, lim, '--', lw=0.9, color=cols[r])
    print(r, 'G_{0,1}=%.10f' % float(G(r, lv, S, 0, 1)), 'G_{0,30}/sup=%.4f' % g[-1])
plt.axhline(1, color='#B8CFD3', lw=1)
plt.xlabel('terms kept after one transformation, $N$')
plt.ylabel('gain per kept term / supremum')
plt.title('Worst starting values (x = 1/9, a/b = 5/18): the gain per kept term grows with N', fontsize=9.5, color='#103449')
plt.text(30, 0.33, 'dashed: limit after many transformations, $A_N^{1/N}$', ha='right', fontsize=8, color='#496779')
plt.legend(loc='lower right', fontsize=8, frameon=False); plt.ylim(0, 1.05); plt.tight_layout()
plt.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gain_per_term.png'))
