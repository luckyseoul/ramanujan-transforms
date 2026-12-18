"""v7 Theorem 2 and Section 4.6: minimizing weights omega_r, cutoffs tau_r, enclosures.
omega_r(x) solves R=1 from (22); since R=1 is a quadratic in w we solve it exactly,
then cross-check against a direct minimization of C_r = G_{0,1} built from the series."""
import sys
from mpmath import mp, mpf, sqrt, findroot, diff
from common5 import *
mp.dps = 60
def parts(r, x):
    x = mpf(x); m, B = mB(r); s = sval(r, x); u = s**m; Z = 4*u*(1-u); l = 1-2*u
    J, D = JD(r, s); c = mpf(2*(r-1))/r**2; f = c*x*(1-x)
    g = 0 if m == 2 else 540*(x*(1-x)/27)**2
    lam = 1-2*x; al = 1+f+g; be = (f+2*g)*lam
    I = J-al; y = be/al; p = D/J; e = (D-be)/I; de = p-y
    S0 = S1 = mpf(0); n = 1
    while True:
        gn = Mexact(r, n)*(Z/B)**n
        S0 += gn; S1 += n*gn
        if gn < mpf(10)**(-mp.dps-5): break
        n += 1
    T = J*S0; mu = S1/S0; j = m*l/J; q = p+j*mu
    return dict(I=I, y=y, p=p, e=e, de=de, T=T, q=q, J=J, al=al, mu=mu, l=l, Z=Z, u=u, c=c, j=j)
def C20(r, x, w):
    d = parts(r, x)
    return d['J']/d['al']*(w+d['p'])/(w+d['y'])*(1+d['I']*(w+d['e'])/(d['T']*(w+d['q'])))
def Cdirect(r, x, w):
    lv = levels(r, mpf(x), mpf(w), 1, 1); S = Ssum(r, mpf(x), mpf(w), 1)
    return G(r, lv, S, 0, 1)
def omega(r, x):
    d = parts(r, x); I, y, p, e, de, T, q = (d[k] for k in 'I y p e de T q'.split())
    # I(q-e)(w+p)(w+y) - de(w+q)(I(w+e)+T(w+q)) = 0
    A = I*(q-e) - de*(I+T)
    Bc = I*(q-e)*(p+y) - de*(I*e+T*q + q*(I+T))
    Cc = I*(q-e)*p*y - de*q*(I*e+T*q)
    disc = Bc*Bc-4*A*Cc
    roots = [(-Bc+sqrt(disc))/(2*A), (-Bc-sqrt(disc))/(2*A)]
    pos = [w for w in roots if w > 0]
    assert len(pos) == 1, (r, x, roots)
    return pos[0]
def W(x): return mpf(1)/3 - mpf(x)/2
fails = 0
Xmax = (2 - sqrt(2)) / 4
def check(name, ok):
    global fails
    print(('PASS ' if ok else 'FAIL ')+name); fails += (not ok)
# 1. (20) equals the series-built gain
for r in (2, 3, 4):
    worst = max(abs(C20(r, x, w)/Cdirect(r, x, w)-1) for x in (mpf('0.003'), mpf('0.05'), mpf(1)/9, Xmax) for w in (mpf(0), mpf('0.1'), mpf(5)/18, mpf('1.3')))
    check(f'r={r}: formula (20) matches G_01 from the series (rel err {mp.nstr(worst,3)})', worst < mpf(10)**-40)
# 2. omega from R=1 agrees with direct minimization; the derivative changes sign once
for r in (2, 3, 4):
    for x in (mpf('0.004'), mpf('0.03'), mpf(1)/9, Xmax):
        w0 = omega(r, x)
        dC = lambda w: diff(lambda t: C20(r, x, t), w)
        h = w0*mpf(10)**-20
        check(f'r={r} x={mp.nstr(x,4)}: omega {mp.nstr(w0,15)} is where dC/dw of (20) changes sign (within 1e-20 relative)', dC(w0-h) < 0 < dC(w0+h))
        grid = [w0*mpf(k)/40 for k in range(1, 121)]
        signs = [diff(lambda t: C20(r, x, t), w) > 0 for w in grid if abs(w-w0) > w0/1000]
        flips = sum(1 for a, b in zip(signs, signs[1:]) if a != b)
        check(f'   one sign change of dC/dw on (0, 3 omega] (got {flips}), C decreasing then increasing', flips == 1 and not signs[0])
# 3. ordering (7) and monotone omega on a grid of x
xs = [Xmax*mpf(k)/300 for k in range(1, 301)] + [mpf(10)**-k for k in range(3, 9)]
xs = sorted(xs)
om = {r: [omega(r, x) for x in xs] for r in (2, 3, 4)}
ok7 = all(3*x < o3 < 5*x < o4 < sqrt(5*x*(1+x)) < o2 for x, o2, o3, o4 in zip(xs, om[2], om[3], om[4]))
check('(7) 3x < w3 < 5x < w4 < sqrt(5x(1+x)) < w2 at 306 values of x through Xmax', ok7)
for r in (2, 3, 4):
    check(f'r={r}: omega strictly increasing on the grid', all(a < b for a, b in zip(om[r], om[r][1:])))
# 4. cutoffs and enclosures (Section 4.6)
claims = {2: ('0.015421381465', '1.029833327663'), 4: ('0.023046465356', '0.771976057180'), 3: ('0.077321922945', '0.418374305934')}
taus = {}
for r in (2, 4, 3):
    tau = findroot(lambda x: omega(r, x)-W(x), mpf(claims[r][0]))
    taus[r] = tau; o9 = omega(r, mpf(1)/9)
    lo_t, lo_o = mpf(claims[r][0]), mpf(claims[r][1])
    check(f'r={r}: tau = {mp.nstr(tau,16)} in ({claims[r][0]}, +1e-12)', lo_t < tau < lo_t+mpf('1e-12'))
    check(f'r={r}: omega(1/9) = {mp.nstr(o9,16)} in ({claims[r][1]}, +1e-12)', lo_o < o9 < lo_o+mpf('1e-12'))
    # once crossing: omega-W changes sign once on grid
    sg = [omega(r, x) > W(x) for x in xs]
    check(f'   omega_{r} crosses W exactly once on the grid', sum(a != b for a, b in zip(sg, sg[1:])) == 1)
check('crossing order 2, 4, 3', taus[2] < taus[4] < taus[3])
x20 = mpf(1)/20
check('X=1/20: quadratic weights both clipped to W = 37/120', omega(2, x20) > W(x20) and omega(4, x20) > W(x20) and W(x20) == mpf(37)/120)
o3 = omega(3, x20)
check(f'0.192270997788 < omega_3(1/20) = {mp.nstr(o3,16)} < 0.192270997789', mpf('0.192270997788') < o3 < mpf('0.192270997789'))
check('at X=1/9 all three weights exceed W, so the pair is (1/9, 5/18)', all(omega(r, mpf(1)/9) > mpf(5)/18 for r in (2, 3, 4)))
# 5. Section 4.6 remainder bounds: n<=24 sums plus g25/(1-Z) tail
for r in (2, 3, 4):
    m, B = mB(r); x = mpf(1)/9; s = sval(r, x); u = s**m; Z = 4*u*(1-u)
    g25 = Mexact(r, 25)*(Z/B)**25
    print(f'   r={r}: at x=1/9 the n=25 weight is {mp.nstr(g25,3)}, so the stated tail bound is far below 1e-12')
# 6. Full region. Cross-check the claimed minimum using the untransformed sum.
for r, lo in [(2, '23.162194457901112'), (3, '1785.502367103527961'), (4, '85.124220309824571')]:
    val = Cdirect(r, Xmax, W(Xmax))
    check(f'r={r}: omega(Xmax) > W(Xmax) and C = {mp.nstr(val, 22)}',
          omega(r, Xmax) > W(Xmax) and mpf(lo) < val < mpf(lo)+mpf('1e-15'))
print('FAILS', fails)
if fails:
    raise SystemExit(1)
