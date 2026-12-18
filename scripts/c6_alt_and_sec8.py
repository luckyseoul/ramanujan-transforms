"""v5 Theorem 9 and Lemma 8 on grids, row 30 and row 33 constants, Section 8 normalization."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, sqrt, pi, exp
from common5 import *
mp.dps = 2500
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
KMAX, NMAX = 2, 4
# Theorem 9 (1): quadratic, 0 < X <= (sqrt2-1)/2, 3X/2 <= w <= 3/8
for r in (2, 4):
    good = True; inv = True; minok = True; incr = True
    Xmax = (sqrt(2)-1)/2
    for X in [Xmax, mpf(1)/5, mpf(1)/10, mpf(1)/50, mpf(1)/1000]:
        for w in [3*X/2, (3*X/2 + mpf(3)/8)/2, mpf(3)/8]:
            x = -X
            lv = levels(r, x, w, 1, KMAX+2); S = Ssum(r, x, w, 1)
            xp, ap, bp = lv[1]
            inv &= 0 < xp <= mpf(1)/9 and xp <= ap/bp <= 1/mpf(3) - xp/2
            Gt = {(k, N): G(r, lv, S, k, N) for k in range(KMAX+1) for N in range(1, NMAX+1)}
            for N in range(1, NMAX+1):
                aN = A(r, N)**(mpf(1)/N)
                good &= Gt[(0, N)] > aN > Gt[(1, N)]
                incr &= all(Gt[(k, N)] < Gt[(k+1, N)] for k in range(1, KMAX))
            incr &= all(Gt[(k, N)] < Gt[(k, N+1)] for k in range(KMAX+1) for N in range(1, NMAX))
            minok &= min(Gt.values()) == Gt[(1, 1)]
    chk(f'Thm 9(1) r={r}: first step enters (5)', inv)
    chk(f'Thm 9(1) r={r}: G0N > A_N^(1/N) > G1N', good)
    chk(f'Thm 9(1) r={r}: increasing in k from k=1 and in N', incr)
    chk(f'Thm 9(1) r={r}: minimum over k,N is G11', minok)
# Theorem 9 (2): cubic, 0 < X <= 1/8, 2X <= w <= 1/4
r = 3; inv = dec = incN = inf = True
for X in [mpf(1)/8, mpf(1)/16, mpf(1)/100, mpf(1)/5000]:
    for w in [2*X, (2*X + mpf(1)/4)/2, mpf(1)/4]:
        lv = levels(r, -X, w, 1, KMAX+2); S = Ssum(r, -X, w, 1)
        for k in range(1, KMAX+2):
            xk, ak, bk = lv[k]; Xk = -xk
            inv &= 0 < Xk <= mpf(1)/8 and 2*Xk <= ak/bk <= mpf(1)/4
        Gt = {(k, N): G(r, lv, S, k, N) for k in range(KMAX+1) for N in range(1, NMAX+1)}
        for N in range(1, NMAX+1):
            aN = A(r, N)**(mpf(1)/N)
            dec &= all(Gt[(k, N)] > Gt[(k+1, N)] > aN for k in range(KMAX))
        incN &= all(Gt[(k, N)] < Gt[(k, N+1)] for k in range(KMAX+1) for N in range(1, NMAX))
        inf &= min(Gt.values()) > 2800
chk('Thm 9(2): region invariant', inv)
chk('Thm 9(2): decreasing in k, above A_N^(1/N)', dec)
chk('Thm 9(2): increasing in N', incN)
chk('Thm 9(2): all gains > 2800', inf)
# Lemma 8 on alternating series: 1-q_n < H_n < 1, (1+Z)H_n <= 1+Z-q_n <= 1 + 3Z/(2(n+1))
good = True
for r in (2, 3, 4):
    for X in [mpf(1)/8, mpf(1)/40]:
        for w in [mpf(1)/10, mpf(1)/4]:
            x = -X; Z = 4*X*(1+X); S = Ssum(r, x, w, 1); tt = terms(r, x, w, 1, 40)
            for n in range(1, 30):
                Hn = (S - sum(tt[:n]))/tt[n]; qn = abs(tt[n+1]/tt[n])
                good &= 1 - qn < Hn < 1 and 1 < (1+Z)*Hn <= 1 + Z - qn <= 1 + 3*Z/(2*(n+1))
chk('Lemma 8 on grid', good)
# Row 30 numbers: z = 1/2, r = 3, eta = 1/6
r = 3; z = mpf(1)/2; lam = sqrt(1-z); x = (1-lam)/2; w = lam/6
s = sval(r, x); u = s**3; xp, ap, bp = step(r, x, w, 1); wp = ap/bp
v = z/108; zp = 4*u*(1-u); vp = zp/108; d = v**3/vp
chk('Row 30: w = 1/(6 sqrt2)', abs(w - 1/(6*sqrt(2))) < 1e-50)
chk(f'Row 30: 11/625 < s < 1/50 (s={float(s):.6f})', mpf(11)/625 < s < mpf(1)/50)
chk('Row 30: u < 1/125000, w/3 < w+ < 1/10, z+ < 1/10000', u < mpf(1)/125000 and w/3 < wp < mpf(1)/10 and zp < mpf(1)/10000)
chk(f'Row 30: v = 1/216, 1/3 < d < 1/2 (d={float(d):.4f})', abs(v - mpf(1)/216) < 1e-50 and mpf(1)/3 < d < mpf(1)/2)
tt = terms(r, x, w, 1, 4)
print(f'  row 30: T3/T0 = {mp.nstr(tt[3]/tt[0], 12)}; paper: 33600*19/216^3 = {mp.nstr(mpf(33600*19)/216**3, 12)}')
chk('Row 30: T3/T0 < 1/14', tt[3]/tt[0] < mpf(1)/14)
# Row 33: z=-1, r=2, eta=1/4 -> w = sqrt2/4
r = 2; z = mpf(-1); lam = sqrt(2); x = (1-lam)/2; w = lam/4; a = 1
tt = terms(r, x, w, 1, 6)
S2a = sum(tt[:2])/w; S4a = sum(tt[:4])/w; T4a = abs(tt[4])/w
print(f'  row 33: S2/a = {mp.nstr(S2a, 15)} (3/8), S4/a = {mp.nstr(S4a, 15)} (1855/4096={mp.nstr(mpf(1855)/4096,15)}), |T4|/a = {mp.nstr(T4a, 15)} (728875/2097152={mp.nstr(mpf(728875)/2097152,15)})')
chk('Row 33 sums', abs(S2a - mpf(3)/8) < 1e-40 and abs(S4a - mpf(1855)/4096) < 1e-40 and abs(T4a - mpf(728875)/2097152) < 1e-40)
s = sval(2, x); xp, ap, bp = step(2, x, w, 1); P = ap/1
chk(f'Row 33: 0.047 < -s < 0.0471, 0.22 < P < 0.224, z+ < 0.01 (s={float(s):.6f}, P={float(P):.5f})', 0.047 < -s < 0.0471 and 0.22 < P < 0.224 and 4*xp*(1-xp) < 0.01)
# Row 33 |r_n| formula
good = True
tt = terms(2, x, w, 1, 60)
for n in range(1, 50):
    rn = abs(tt[n+1]/tt[n]); f = 1 - 1/mpf(2*(n+1)) + (2*n+1)/mpf(8*(n+1)**3*(4*n+1))
    good &= abs(rn - f) < 1e-40
chk('Row 33: |r_n| = 1 - 1/(2(n+1)) + (2n+1)/(8(n+1)^3(4n+1))', good)
# Section 8: Ramanujan normalization gives S = 1/pi
r = 4; x0 = 1/(19602*(9801 + 1820*sqrt(29))); a0 = 2206*sqrt(2)/9801; b0 = sqrt(58)
chk('9801^2 - 29*1820^2 = 1', 9801**2 - 29*1820**2 == 1)
chk('S = 1/pi for the displayed normalization', abs(Ssum(4, x0, a0, b0) - 1/pi) < mpf(10)**-2400)
z0 = 4*x0*(1-x0); chk('v0 = 396^-4', abs(z0/256 - mpf(396)**-4) < mpf(10)**-2400)
chk('b0 lam0 = 52780 sqrt2 / 9801', abs(b0*(1-2*x0) - 52780*sqrt(2)/9801) < mpf(10)**-2400)
print('ALL PASS' if ok else 'SOME FAIL')
