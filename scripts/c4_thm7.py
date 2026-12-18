"""v5 Theorem 7 (Section 5): transition curves for r = 2, 4, no transition for r = 3,
the gamma_r, u1, u2, v1, v2 table, D0(0, rho) and its x-derivative at the zero."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, findroot
from common5 import *
mp.dps = 200
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
def UV(r, x, w):
    m, B = mB(r); S = Ssum(r, x, w, 1)
    up, ap, bp = step(r, x, w, 1)
    Rm = S - partial(r, x, w, 1, m); R1p = S - ap
    A1 = A(r, 1); P = ap; Sm = partial(r, x, w, 1, m)
    return Rm/(A1*R1p), P/Sm
def G01(r, x, w): U, V = UV(r, x, w); return A(r, 1)*U*V
def G11(r, x, w):
    lv = levels(r, x, w, 1, 2); S = Ssum(r, x, w, 1); return G(r, lv, S, 1, 1)
gam = {2: lambda w: 32*(w+3)/(27*(w+2)), 3: lambda w: mpf(39)*(w+4)/(16*(w+3)), 4: lambda w: 4*(w+3)/(3*(w+2))}
for r in (2, 3, 4):
    good = True
    for w in [mpf(0), mpf(1)/3, 2, 10]:
        x = mpf(10)**-12
        U, V = UV(r, x, w)
        good &= abs((U-1)/x + gam[r](w)) < 1e-9
    chk(f'r={r} U = 1 - gamma_r(w) x + O(x^2)', good)
tab = {2: dict(u1=lambda p: mpf(-16)/9, u2=lambda p: (512*p+1825)/mpf(1728), v1=lambda p: 13/(4*(2*p+1)),
               v2=lambda p: (52*p**2-88*p+125)/(16*(2*p+1)**2)),
       4: dict(u1=lambda p: mpf(-2), u2=lambda p: (256*p+1017)/mpf(768), v1=lambda p: 39/(4*(8*p+3)),
               v2=lambda p: 3*(832*p**2-1280*p+1509)/(64*(8*p+3)**2))}
for r in (2, 4):
    good = True
    for p in [mpf(0), mpf(1)/4, mpf(53)/128, mpf(15)/64, 1, 3]:
        x = mpf(10)**-9
        U, V = UV(r, x, p*x); t = tab[r]
        q = [(U-1)/x, (U-1-t['u1'](p)*x)/x**2, (V-1)/x, (V-1-t['v1'](p)*x)/x**2]
        e = [t['u1'](p), t['u2'](p), t['v1'](p), t['v2'](p)]
        good &= all(abs(a-b) < 1e-5*(1+abs(b)) for a, b in zip(q, e))
    chk(f'r={r} u1,u2,v1,v2 table (first and second order quotients at x=1e-9)', good)
D0f = {2: lambda p: (53-128*p)/(36*(2*p+1)), 4: lambda p: (15-64*p)/(4*(8*p+3))}
rho0 = {2: (mpf(53)/128, mpf(-3209)/131072, mpf(-3209)/67392), 4: (mpf(15)/64, mpf(-915)/32768, mpf(-305)/3328)}
for r in (2, 4):
    good = True
    for p in [mpf(0), mpf(1)/5, mpf(1)/2, 2]:
        x = mpf(10)**-10
        D0 = (G01(r, x, p*x) - G11(r, x, p*x))/(A(r, 1)*x)
        good &= abs(D0 - D0f[r](p)) < 1e-8
    chk(f'r={r} D0(0, rho) formula', good)
    # zero curve: rho(x)
    slopes = []
    for e in (6, 7, 8):
        x = mpf(10)**-e
        rho = findroot(lambda q: G01(r, x, q*x) - G11(r, x, q*x), rho0[r][0])
        slopes.append((rho - rho0[r][0])/x)
    print(f'  r={r} (rho(x)-rho(0))/x at x=1e-6,1e-7,1e-8: {[mp.nstr(v, 10) for v in slopes]}; claimed {mp.nstr(rho0[r][1], 10)}')
    chk(f'r={r} rho_r(x) = rho(0) + slope x', abs(slopes[-1] - rho0[r][1]) < 1e-6)
    # d/dx D0 at the zero
    p = rho0[r][0]
    h = mpf(10)**-8
    D0a = (G01(r, h, p*h) - G11(r, h, p*h))/(A(r, 1)*h)
    D0b = (G01(r, 2*h, p*2*h) - G11(r, 2*h, p*2*h))/(A(r, 1)*2*h)
    der = (D0b - D0a)/h
    print(f'  r={r} dD0/dx at zero ~ {mp.nstr(der, 10)}; claimed {mp.nstr(rho0[r][2], 10)}')
    chk(f'r={r} dD0/dx at the zero', abs(der - rho0[r][2]) < 1e-5)
    # consistency: slope = -(dD0/dx)/(dD0/drho)
    dD0dr = {2: lambda q: (-128*36*(2*q+1) - (53-128*q)*72)/(36*(2*q+1))**2,
             4: lambda q: (-64*4*(8*q+3) - (15-64*q)*32)/(4*(8*q+3))**2}[r](p)
    chk(f'r={r} implicit-function slope matches', abs(-rho0[r][2]/dD0dr - rho0[r][1]) < 1e-30)
    # sign assertions
    x = mpf(10)**-4
    lo = G01(r, x, (p-mpf(1)/20)*x) > G11(r, x, (p-mpf(1)/20)*x)
    hi = G01(r, x, (p+mpf(1)/20)*x) < G11(r, x, (p+mpf(1)/20)*x)
    chk(f'r={r} G01 > G11 below the curve, < above (x=1e-4)', lo and hi)
# cubic: no transition
good = True
for x in [mpf(10)**-3, mpf(1)/100, mpf(1)/30]:
    for w in [mpf(0), x/10, x, mpf(1)/10, 1, 100, 10**6]:
        good &= G01(3, x, w) < G11(3, x, w)
chk('r=3 G01 < G11 for w in [0, 1e6] at x = 1e-3, 1e-2, 1/30', good)
# where the quadratic transition sits relative to region (5): rho < 1 so the curve lies below w = x
print('  quadratic zero curves at rho(0) = 53/128 ~ 0.414 and 15/64 ~ 0.234, both below the region edge w = x')
# G11/A1 = 1 - gamma_r(0) x^2/(2r)^2 + O(x^3) at w = rho x
good = True
for r in (2, 4):
    for p in [mpf(0), mpf(1)/2, 2]:
        x = mpf(10)**-7
        q = (G11(r, x, p*x)/A(r, 1) - 1)/x**2
        good &= abs(q + gam[r](0)/(2*r)**2) < 1e-5
chk('G11/A1 = 1 - gamma_r(0) x^2/(2r)^2 + O(x^3)', good)
print('ALL PASS' if ok else 'SOME FAIL')
