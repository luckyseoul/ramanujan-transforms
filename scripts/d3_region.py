"""v7 (8): brute-force grid minimum of C_r over 0<x<=X, l_r<=w<=W for several cutoffs X,
and the bound 1 < H < 1/l^2 used in Section 4.4 (H = R1+/T1+)."""
from mpmath import mp, mpf
exec(open('d1_numeric.py').read().split('fails = 0')[0])
mp.dps = 40
fails = 0
for X in (mpf('0.01'), mpf('0.02'), mpf(1)/20, mpf('0.08'), mpf(1)/9, (2 - sqrt(2))/4):
    for r in (2, 3, 4):
        best = None
        for i in range(1, 61):
            x = X if i == 60 else X*i/60; lo = 0 if r == 3 else x; Wx = W(x)
            for k in range(0, 41):
                w = Wx if k == 40 else lo + (Wx-lo)*k/40
                cv = C20(r, x, w)
                if best is None or cv < best[0]: best = (cv, x, w)
        wc = min(omega(r, X), W(X)); cstar = C20(r, X, wc)
        ok = best[1] == X and cstar <= best[0]
        fails += not ok
        print(('PASS' if ok else 'FAIL'), f'r={r} X={mp.nstr(X,4)}: grid min at x={mp.nstr(best[1],5)}, w={mp.nstr(best[2],5)}; claimed pair (X, {mp.nstr(wc,8)}) gives C={mp.nstr(cstar,12)} <= grid {mp.nstr(best[0],12)}')
# H bound: H-1 = sum_{n>=2} (g_n/g_1)(P+mnl)/(P+ml) <= sum n c_n Z^(n-1), with c_n = M_n/(M_1 B^(n-1)); n c_n < 1 for n>=2
for r in (2, 3, 4):
    m, B = mB(r)
    worst = max(n*mpf(Mexact(r, n))/(Mexact(r, 1)*mpf(B)**(n-1)) for n in range(2, 400))
    print(('PASS' if worst < 1 else 'FAIL'), f'r={r}: max over 2<=n<400 of n M_n/(M_1 B^(n-1)) = {mp.nstr(worst,6)} < 1, so H < 1/(1-Z) = 1/l^2')
    fails += worst >= 1
print('FAILS', fails)

if fails:
    raise SystemExit(1)
