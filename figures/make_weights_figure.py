"""Figure 1 of the note: minimizing weights omega_r(X) against the cutoff X, with the limit W(X)=1/3-X/2.
omega_r is the positive root of R=1 in (22), computed in scripts/d1_numeric.py."""
import os, sys
here = os.path.dirname(os.path.abspath(__file__)); sd = os.path.join(here, '..', 'scripts')
sys.path.insert(0, sd); os.chdir(sd)
exec(open('d1_numeric.py').read().split('fails = 0')[0])
mp.dps = 30
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
cols = {2: '#103449', 4: '#006862', 3: '#8A5A00'}
names = {2: 'Signature 2', 4: 'Signature 4', 3: 'Signature 3'}
Xs = [mpf(1)/9*k/400 for k in range(1, 401)]
fig, ax = plt.subplots(figsize=(7, 3.9), dpi=170)
Wv = [float(W(x)) for x in Xs]; xf = [float(x) for x in Xs]
ax.plot([0]+xf, [1/3]+Wv, color='#B8CFD3', lw=4, solid_capstyle='butt', zorder=1)
ax.text(0.036, 0.345, 'Weight limit W(X)', color='#496779', fontsize=8.5)
for r in (2, 4, 3):
    om = [float(omega(r, x)) for x in Xs]
    tau = float(findroot(lambda x: omega(r, x)-W(x), mpf({2: '0.0154', 4: '0.023', 3: '0.0773'}[r])))
    ax.plot([0]+xf, [0]+[min(o, w) for o, w in zip(om, Wv)], color=cols[r], lw=2, zorder=3)
    ax.plot([x for x, o, w in zip(xf, om, Wv) if o >= w], [o for o, w in zip(om, Wv) if o >= w], '--', color=cols[r], lw=1.3, zorder=2)
    ax.plot([tau], [1/3-tau/2], 'o', color=cols[r], ms=4, zorder=4)
    ax.axvline(tau, color=cols[r], lw=0.6, ls=':', ymax=(1/3-tau/2)/1.1)
    ax.text(xf[-1]+0.001, om[-1], names[r], color=cols[r], fontsize=8.5, va='center', fontweight='bold')
ax.set_xlim(0, 1/9+0.028); ax.set_ylim(0, 1.1)
ax.set_xticks([0, 0.02, 0.04, 0.06, 0.08, 0.10, 1/9]); ax.set_xticklabels(['0', '0.02', '0.04', '0.06', '0.08', '0.10', '1/9'])
ax.set_xlabel('Upper limit on x  (X)'); ax.set_ylabel('Minimizing weight  w')
ax.text(0.004, 1.02, 'Solid: minimizing weight. Dashed: where it would go without the limit.', fontsize=8, color='#496779')
for sp_ in ('top', 'right'): ax.spines[sp_].set_visible(False)
plt.tight_layout(); plt.savefig(os.path.join(here, 'fig1_weights.png'))
print('saved')
