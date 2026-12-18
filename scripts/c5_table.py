"""v5 Section 7: the 25 formulas, rows 12-36 of Milla-Chen Table 1 (data as listed in
arXiv:2401.05419v2; row 12 constants 3 + 20n restored from the classical series 8/pi).
Each row: p/pi = sum (1/2)_n (q)_n (1-q)_n / n!^3 (r + s n) t^n, i.e. sum M_n (t/B)^n (r + s n).
Checks: the sum equals p/pi; the region statements; Corollary 10 (monotone in N at every level,
and the stated dependence on k); Theorem 9 hypotheses for the alternating rows."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, sqrt, pi
from common5 import *
mp.dps = 3000
Q = mpf
rows = {12: (8, 4, 3, 20, Q(-1)/4), 13: (72, 4, 23, 260, Q(-1)/324), 14: (3528, 4, 1123, 21460, Q(-1)/777924),
 15: (9*sqrt(7), 4, 8, 65, Q(-256)/3969), 16: (16*sqrt(3)/3, 4, 3, 28, Q(-1)/48), 17: (288*sqrt(5)/5, 4, 41, 644, Q(-1)/25920),
 18: (Q(9)/2, 4, 1, 7, Q(32)/81), 19: (2*sqrt(3), 4, 1, 8, Q(1)/9), 20: (9*sqrt(2)/4, 4, 1, 10, Q(1)/81),
 21: (49*sqrt(3)/9, 4, 3, 40, Q(1)/2401), 22: (18*sqrt(11), 4, 19, 280, Q(1)/9801), 23: (9801*sqrt(2)/4, 4, 1103, 26390, Q(1)/99**4),
 24: (12*sqrt(3), 3, 7, 51, Q(-1)/16), 25: (96*sqrt(3), 3, 53, 615, Q(-1)/1024), 26: (1500*sqrt(3), 3, 827, 14151, Q(-1)/250000),
 27: (4*sqrt(3)/3, 3, 1, 5, Q(-9)/16), 28: (4*sqrt(15)/5, 3, 1, 9, Q(-1)/80), 29: (108*sqrt(7)/7, 3, 13, 165, Q(-1)/3024),
 30: (3*sqrt(3), 3, 1, 6, Q(1)/2), 31: (Q(27)/4, 3, 2, 15, Q(2)/27), 32: (15*sqrt(3)/2, 3, 4, 33, Q(4)/125),
 33: (2, 2, 1, 4, Q(-1)), 34: (2*sqrt(2), 2, 1, 6, Q(-1)/8), 35: (4, 2, 1, 6, Q(1)/4), 36: (16, 2, 5, 42, Q(1)/64)}
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
KMAX, NMAX = 2, 5
summary = []
for row, (p, r, a0, s0, z) in rows.items():
    m, B = mB(r)
    lam = sqrt(1-z); x = (1-lam)/2; a = mpf(a0); b = mpf(s0)/lam; w = a/b
    S = Ssum(r, x, a, b)
    sum_ok = abs(S*pi - p) < mpf(10)**-2900
    lv = levels(r, x, a, b, KMAX+2)
    Gt = {(k, N): G(r, lv, S, k, N) for k in range(KMAX+1) for N in range(1, NMAX+1)}
    incN = all(Gt[(k, N+1)] > Gt[(k, N)] for k in range(KMAX+1) for N in range(1, NMAX))
    def pattern(N):
        g = [Gt[(k, N)] for k in range(KMAX+1)]
        if all(g[i] < g[i+1] for i in range(KMAX)): return 'increase'
        if all(g[i] > g[i+1] for i in range(KMAX)): return 'decrease'
        if g[0] > g[1] and all(g[i] < g[i+1] for i in range(1, KMAX)): return 'drop then increase'
        return 'other'
    pats = set(pattern(N) for N in range(1, NMAX+1))
    region = ''
    if x > 0:
        lo = x if r in (2, 4) else 0
        inside = lo <= w <= 1/mpf(3) - x/2 and x <= mpf(1)/9
        if not inside:  # first step enters (5)?
            xp, ap, bp = lv[1]; wp = ap/bp
            inside1 = (x if r in (2, 4) else 0) is not None and 0 < xp <= mpf(1)/9 and ((xp if r in (2, 4) else 0) <= wp <= 1/mpf(3) - xp/2)
            region = 'not in (5); first step enters (5)' if inside1 else 'not in (5), first step outside too'
        else:
            region = 'in (5)'
    else:
        X = -x
        if m == 2: region = f'Thm 9(1) hyp: {bool(X <= (sqrt(2)-1)/2 + mpf(10)**-50 and 3*X/2 <= w <= mpf(3)/8)}'
        else: region = f'Thm 9(2) hyp: {bool(X <= mpf(1)/8 and 2*X <= w <= mpf(1)/4)}'
        if m == 2:
            AN = [A(r, N)**(mpf(1)/N) for N in range(1, NMAX+1)]
            t9 = all(Gt[(0, N)] > AN[N-1] > Gt[(1, N)] for N in range(1, NMAX+1))
            mn = min(Gt.values()) == Gt[(1, 1)]
            region += f'; G0N > A_N^(1/N) > G1N: {t9}; min is G11: {mn}'
        else:
            AN = [A(r, N)**(mpf(1)/N) for N in range(1, NMAX+1)]
            t9 = all(Gt[(k, N)] > AN[N-1] for k in range(KMAX+1) for N in range(1, NMAX+1))
            region += f'; all G > A_N^(1/N): {t9}; G21 = {mp.nstr(Gt[(2,1)], 12)}'
    summary.append((row, r, 'pos' if z > 0 else 'neg', sum_ok, incN, pats))
    print(f'row {row}: r={r} z={mp.nstr(z, 8)} x={mp.nstr(x, 8)} w={mp.nstr(w, 8)} sum ok={sum_ok} incr in N={incN} k-pattern={pats} | {region} | C={mp.nstr(Gt[(0,1)], 20)}')
exp = {**{i: 'increase' for i in [18, 19, 20, 21, 22, 23, 30, 31, 32, 35, 36]},
       **{i: 'drop then increase' for i in [12, 13, 14, 15, 16, 17, 33, 34]},
       **{i: 'decrease' for i in [24, 25, 26, 27, 28, 29]}}
chk('all 25 sums equal p/pi', all(sv[3] for sv in summary))
chk('all 25: G strictly increasing in N at levels k=0..2, N=1..5', all(sv[4] for sv in summary))
chk('k-dependence matches the Corollary 10 table for all 25 rows', all(sv[5] == {exp[sv[0]]} for sv in summary))
for sv in summary:
    if sv[5] != {exp[sv[0]]}: print('   mismatch row', sv[0], sv[5], 'expected', exp[sv[0]])
print('ALL PASS' if ok else 'SOME FAIL')
