"""v5 basics: M_n ratio, A_1, Lemma 4 ratios and limits, S preserved by the step,
D = x(1-x) dJ/dx, Lemma 3 first ratios, (9), (10), (11), (12), d >= (1-x)^6."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, diff, log, sqrt, fraction
from fractions import Fraction as Fr
from common5 import *
mp.dps = 60
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
for r in (2, 3, 4):
    m, B = mB(r)
    # M ratio formula
    good = all(abs(mpf(Mexact(r, n+1))/Mexact(r, n) - B*Uratio(r, n+1)) < mpf(10)**-40 for n in range(30))
    chk(f'r={r} M_(n+1)/M_n = B prod(n+p)/(n+1)^3', good)
    A1 = Fr(Mexact(r, m), Mexact(r, 1)); print(f'  r={r} A1 = {A1}')
    hs = [Fr(Mexact(r, m*(j+1))*Mexact(r, j), Mexact(r, m*j)*Mexact(r, j+1)) for j in range(0, 60)]
    print(f'  r={r} h1/h0 = {hs[1]/hs[0]}, h_59 = {float(hs[59]):.4f}, B^(m-1) = {B**(m-1)}')
    chk(f'r={r} h_j strictly increasing (j<60) and below B^(m-1)', all(hs[i] < hs[i+1] < B**(m-1) for i in range(59)))
    chk(f'r={r} A_N >= A1^N and h_N^N/A_N >= h1/h0 (N<40)',
        all(Fr(Mexact(r, m*N), Mexact(r, N)) >= A1**N and hs[N]**N / Fr(Mexact(r, m*N), Mexact(r, N)) >= hs[1]/hs[0] for N in range(1, 40)))
    # S preserved, D formula, F(x) = J F(u)
    worst = 0; worstD = 0
    for x in [mpf(1)/9, mpf(1)/30, mpf(1)/1000, mpf('0.3'), mpf(-1)/8, mpf('-0.2')]:
        for (a, b) in [(mpf(1)/5, 1), (0, 1), (1, mpf(3)/7)]:
            u, ap, bp = step(r, x, a, b)
            worst = max(worst, abs(Ssum(r, u, ap, bp) - Ssum(r, x, a, b)))
        Jx = lambda y: JD(r, sval(r, y))[0]
        worstD = max(worstD, abs(x*(1-x)*diff(Jx, x) - JD(r, sval(r, x))[1]))
    chk(f'r={r} S preserved (max diff {float(worst):.1e})', worst < mpf(10)**-45)
    chk(f'r={r} D = x(1-x) dJ/dx (max diff {float(worstD):.1e})', worstD < mpf(10)**-30)
    # x as function of s
    s0 = mpf('0.0123'); xs = 1 - ((1-s0)/(1+(r-1)*s0))**m
    chk(f'r={r} s(x(s)) = s', abs(sval(r, xs) - s0) < mpf(10)**-50)
# Lemma 3: r1, r2 max at h=0, r=2; r1 <= 27z/32 ; r2 <= 125z/144
def rn_over_z(r, n, h):
    pr = mpf(1)
    for p in plist(r): pr *= (n+p)/(n+1)
    return (n+1+h)/(n+h)*pr
mx1 = max(rn_over_z(r, 1, h) for r in (2, 3, 4) for h in [mpf(i)/100 for i in range(0, 400)])
mx2 = max(rn_over_z(r, 2, h) for r in (2, 3, 4) for h in [mpf(i)/100 for i in range(0, 400)])
print(f'  max r1/z = {mx1} (27/32 = {mpf(27)/32}); max r2/z = {mx2} (125/144 = {mpf(125)/144})')
chk('Lemma 3 r1 <= 27z/32, r2 <= 125z/144, attained at h=0, r=2', abs(mx1-mpf(27)/32) < 1e-40 and abs(mx2-mpf(125)/144) < 1e-40)
# rn increasing to z for n>=1 (positive x, any h>=0)
good = True
for r in (2, 3, 4):
    for h in [0, mpf(1)/10, 1, 5]:
        vals = [rn_over_z(r, n, h) for n in range(1, 200)]
        good &= all(vals[i] < vals[i+1] < 1 for i in range(len(vals)-1))
chk('Lemma 3 r_n/z increasing for n>=1 and < 1', good)
# (9), (10), (11), (12) on grid
g9 = g10 = g11 = g12 = g6 = True
for r in (2, 3, 4):
    m, B = mB(r)
    for i in range(1, 401):
        x = mpf(i)/3600  # (0, 1/9]
        t = tval(r, x); s = sval(r, x); u = s**m; J, D = JD(r, s)
        g9 &= 0 < u < x**2/14 <= x/126 + 1e-50
        for w in [0, x, mpf(5)/18, 1/mpf(3) - x/2]:
            P = J*w + D; g9 &= (w < P <= w + x)
        z = 4*x*(1-x); v = z/B; zp = 4*u*(1-u); vp = zp/B; d = v**m/vp
        if r == 2: dd = t**3*((1+t)/2)**6
        if r == 3: dd = t**8*((1+t+t*t)/3)**2*((1+2*t)/3)**6
        if r == 4: dd = t**3*((1+t)/2)*((1+3*t)/4)**4
        g10 &= abs(d/dd - 1) < mpf(10)**-40
        g6 &= d >= (1-x)**6
        if r in (2, 4): g11 &= d <= (1-x)**3*(1+x**2/4) <= 1 - 3*x + 13*x**2/4
        if r == 3: g12 &= log(d) <= mpf(8)/3*log(1-x) - 2*x
chk('(9) 0<u<x^2/14<=x/126 and w<P<=w+x on (0,1/9]', g9)
chk('(10) d formulas', g10); chk('d >= (1-x)^6', g6); chk('(11) quadratic d bound', g11); chk('(12) cubic log d bound', g12)
print('ALL PASS' if ok else 'SOME FAIL')
