"""v5 Theorem 1, Lemma 5, (16), (17) on a grid over region (5), r = 2, 3, 4."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, log
from fractions import Fraction as Fr
from common5 import *
mp.dps = 2500
KMAX, NMAX = 2, 5
xs = [mpf(1)/9, mpf(1)/12, mpf(1)/20, mpf(1)/50, mpf(1)/200, mpf(1)/2000]
fails = {}
def bad(name, info):
    fails.setdefault(name, []).append(tuple(float(i) if not isinstance(i,int) else i for i in info))
minC = {}
for r in (2, 3, 4):
    m, B = mB(r); Bm = B**(m-1)
    for x in xs:
        lo = x if r in (2, 4) else mpf(0); W = 1/mpf(3) - x/2
        for w in [lo, lo + (W-lo)/3, lo + 2*(W-lo)/3, W]:
            lv = levels(r, x, w, 1, KMAX+2)
            S = Ssum(r, x, w, 1)
            for j in range(1, KMAX+3):  # S preserved
                if abs(Ssum(r, *lv[j]) - S) > mpf(10)**-2000: bad('S preserved', (r, x, w, j))
            Gt = {(k, N): G(r, lv, S, k, N) for k in range(KMAX+1) for N in range(1, NMAX+1)}
            C = Gt[(0, 1)]
            key = (r,); 
            if key not in minC or C < minC[key][0]: minC[key] = (C, x, w)
            for k in range(KMAX+1):
                for N in range(1, NMAX+1):
                    g = Gt[(k, N)]
                    if not (C <= g < Bm): bad('C <= G < B^(m-1)', (r, x, w, k, N))
                    if (k, N) != (0, 1) and not g > C: bad('equality only at (0,1)', (r, x, w, k, N))
                    if k < KMAX and not Gt[(k+1, N)] > g: bad('increasing in k', (r, x, w, k, N))
                    if N < NMAX and not Gt[(k, N+1)] > g: bad('increasing in N', (r, x, w, k, N))
            # region invariance and Lemma 5 etc. at each level k
            for k in range(KMAX+1):
                xk, ak, bk = lv[k]; xp, ap, bp = lv[k+1]
                wk = ak/bk; lam = 1-2*xk; lamp = 1-2*xp; zk = 4*xk*(1-xk); zp = 4*xp*(1-xp)
                P = ap/bk; wp = ap/bp
                lok = xk if r in (2, 4) else 0
                if not (0 < xk <= mpf(1)/9 and lok <= wk <= 1/mpf(3) - xk/2): bad('region invariant', (r, x, w, k))
                d = (zk/B)**m/(zp/B)
                Sk = Ssum(r, xk, ak, bk)
                tk = terms(r, xk, ak, bk, m*(NMAX+2)+2); tp = terms(r, xp, ap, bp, NMAX+3)
                def Hn(tt, n, Sv): return (Sv - sum(tt[:n]))/tt[n]
                Kl = {}
                for N in range(1, NMAX+2):
                    LN = (wk + m*N*lam)/(P + m*N*lamp)
                    VN = sum(tp[:N])/sum(tk[:m*N])
                    HmN = Hn(tk, m*N, Sk); HpN = Hn(tp, N, Sk)
                    KN = LN*HmN/HpN*VN; Kl[N] = KN
                    if N <= NMAX:
                        gN = Gt[(k, N)] if k <= KMAX else None
                        if abs(gN**N/(A(r, N)*d**N*KN) - 1) > mpf(10)**-1500: bad('(7) factorization', (r, x, w, k, N))
                        Bk = gN/A(r, N)**(mpf(1)/N)
                        if not (1 - 9*xk < Bk < 1 - xk/10): bad('(16)', (r, x, w, k, N, float(Bk)))
                    if not ((1-2*xk)/(1+xk/2) < LN <= 1 - 5*xk/3): bad('(13) L bounds', (r, x, w, k, N))
                    if not (1 < VN <= 1 + mpf(3)/2*xk*zk**(2*N-2)): bad('(14) V bounds', (r, x, w, k, N, float(VN-1), float(1.5*xk*zk**(2*N-2))))
                    if not VN**N < mpf(6)/5: bad('(14) V^N', (r, x, w, k, N))
                    if not LN*VN < 1: bad('L V < 1', (r, x, w, k, N))
                    if not KN < mpf(81)/49: bad('K < 81/49', (r, x, w, k, N))
                    Rm = Sk - sum(tk[:m*N]); Rp = Sk - sum(tp[:N])
                    if not Rm/Rp > 1: bad('R_mN/R+_N > 1', (r, x, w, k, N))
                    HpN1 = Hn(tp, N+1, Sk)
                    if not (HpN/HpN1)**N >= 1 - 3*zp/2 > mpf(99)/100: bad('(H+_N/H+_N+1)^N', (r, x, w, k, N))
                    if m == 2 and N == 1:
                        if not (LN <= 1 - mpf(19)/10*xk and VN <= 1 + mpf(7)/6*xk): bad('(15)', (r, x, w, k))
                for N in range(1, NMAX):
                    LN = (wk + m*N*lam)/(P + m*N*lamp); LN1 = (wk + m*(N+1)*lam)/(P + m*(N+1)*lamp)
                    if not (LN1/LN)**N >= mpf(41)/42: bad('(13) L ratio', (r, x, w, k, N))
                    hN = A(r, N+1)/A(r, N)
                    lhs = (Gt[(k, N+1)]/Gt[(k, N)])**(N*(N+1))
                    rhs = hN**N/(A(r, N)*Kl[N])*(Kl[N+1]/Kl[N])**N
                    if abs(lhs/rhs - 1) > mpf(10)**-1400: bad('(17) identity', (r, x, w, k, N))
            # limits: G_{k,N} -> A_N^(1/N) as k grows (look at k=KMAX)
    print(f'r={r}: smallest C on grid = {float(minC[(r,)][0]):.12f} at x={float(minC[(r,)][1]):.5f}, w={float(minC[(r,)][2]):.5f}')
names = ['S preserved', 'C <= G < B^(m-1)', 'equality only at (0,1)', 'increasing in k', 'increasing in N', 'region invariant',
         '(7) factorization', '(16)', '(13) L bounds', '(13) L ratio', '(14) V bounds', '(14) V^N', 'L V < 1', 'K < 81/49',
         'R_mN/R+_N > 1', '(H+_N/H+_N+1)^N', '(15)', '(17) identity']
for n in names:
    print(('FAIL ' if n in fails else 'PASS ') + n + ('' if n not in fails else f'  {len(fails[n])} cases, e.g. {fails[n][:3]}'))
print('ALL PASS' if not fails else 'SOME FAIL')
