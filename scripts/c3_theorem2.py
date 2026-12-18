"""v5 Theorem 2: C* values at (1/9, 5/18), dense grid minimum over (5), and an
independent exact rebuild of the 27-entry sign certificate of Section 4.1."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf
import sympy as sp
from common5 import *
mp.dps = 120
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
encl = {2: ('23.656616493089645', '23.656616493089646'),
        3: ('1976.307604772334477', '1976.307604772334478'),
        4: ('88.472385948642275', '88.472385948642276')}
def Cval(r, x, w):
    lv = levels(r, x, w, 1, 1); S = Ssum(r, x, w, 1); return G(r, lv, S, 0, 1)
for r in (2, 3, 4):
    c = Cval(r, mpf(1)/9, mpf(5)/18)
    print(f'  r={r} C at (1/9,5/18) = {mp.nstr(c, 25)}')
    chk(f'r={r} enclosure', mpf(encl[r][0]) < c < mpf(encl[r][1]))
    # dense grid over (5)
    best = None
    for i in range(1, 121):
        x = mpf(i)/1080
        lo = x if r in (2, 4) else mpf(0); W = 1/mpf(3) - x/2
        for j in range(0, 41):
            w = lo + (W-lo)*j/40
            cv = Cval(r, x, w)
            if best is None or cv < best[0]: best = (cv, x, w)
    print(f'  r={r} grid min {mp.nstr(best[0], 15)} at x={mp.nstr(best[1], 6)}, w={mp.nstr(best[2], 6)}')
    chk(f'r={r} grid minimum at (1/9, 5/18)', best[1] == mpf(1)/9 and abs(best[2]-mpf(5)/18) < 1e-30)
# ---- exact sign certificate -------------------------------------------------
s, Y = sp.symbols('s Y')
tab = {2: (sp.Rational(1, 80), sp.Rational(30, 1000), 24),
       3: (sp.Rational(11, 1000), sp.Rational(14, 1000), 1990),
       4: (sp.Rational(1, 160), sp.Rational(15, 1000), 90)}
claimed = {2: [6, 8, 8, 9, 12, 18, 7, 13, 24], 3: [14, 18, 18, 18, 25, 41, 13, 32, 50], 4: [5, 8, 8, 8, 10, 19, 7, 13, 24]}
def cert(expr, L, R):
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    pn, pd = sp.Poly(num, s), sp.Poly(den, s)
    if pd.eval(R) < 0: pn, pd = -pn, -pd
    res = True
    for p in (pn, pd):
        d = p.degree(); cs = p.all_coeffs()[::-1]
        q = sp.Poly(sum(cs[i]*(L + R*Y)**i*(1+Y)**(d-i) for i in range(d+1)), Y)
        co = q.all_coeffs()
        res &= all(c >= 0 for c in co) and co[0] > 0 and (L == 0 or co[-1] > 0)
    return res, max(pn.degree(), pd.degree())
for r in (2, 3, 4):
    m = 2 if r != 3 else 3
    a0, b0, K = tab[r]
    x = 1 - ((1-s)/(1+(r-1)*s))**m
    sstar = sp.nsolve(x - sp.Rational(1, 9), s, 0.01)
    chk(f'r={r} 0 < a0 < b0-0.001 < s* < b0 (s* = {float(sstar):.6f})', 0 < a0 < b0 - sp.Rational(1, 1000) < sstar < b0)
    lam = 1 - 2*x; u = s**m; l = 1 - 2*u; Z = 4*u*(1-u)
    J = {2: (1+s)**2, 3: (1+2*s)**2, 4: 1+3*s}[r]
    D = {2: 2*s*(1-s), 3: 4*s*(1-s**3)/(1+2*s), 4: 3*s*(1-s**2)/(1+3*s)}[r]
    c = sp.Rational(2*(r-1), r*r); f = c*x*(1-x)
    g = 0 if m == 2 else 540*(x*(1-x)/27)**2
    al = 1 + f + g; be = (f + 2*g)*lam
    I = J - al; E = D - be
    Wb = sp.Rational(1, 3) - x/2
    Pb = J*Wb + D; Yb = al*Wb + be
    Vb = Pb/Yb
    Qb = (I*Wb + E)/(c*u*(1-u)*(Pb + m*l))
    Q0 = E/(c*u*(1-u)*(D + m*l))
    hb = Pb/(m*l)
    D1 = (0, b0); D2 = (0, a0); D3 = (b0 - sp.Rational(1, 1000), b0); D4 = (a0, b0)
    tests = [('I', I, D1), ('E', E, D1), ('I(D+ml)-EJ', I*(D+m*l) - E*J, D1),
             ('1+Q0 l^2-K', 1 + Q0*l**2 - K, D2), ('K-Vb(1+Qb)', K - Vb*(1+Qb), D3),
             ('(Ea-Ib)/(PbYb)-I/E+J/(D+m/l)', (E*al - I*be)/(Pb*Yb) - I/E + J/(D + m/l), D4),
             ("(Z/(1+hb))'", sp.diff(Z/(1+hb), s), D1), ("Vb'", sp.diff(Vb, s), D1),
             ("-(Vb Qb)'-Vb'/l^2", -sp.diff(Vb*Qb, s) - sp.diff(Vb, s)/l**2, D1)]
    degs = []
    for (name, ex, (L, R)), cd in zip(tests, claimed[r]):
        res, dg = cert(ex, L, R); degs.append(dg)
        chk(f'r={r} sign {name} on [{L},{R}]: certificate {"holds" if res else "FAILS"}; degree {dg} (claimed {cd})', res)
    print(f'  r={r} degrees {degs} vs claimed {claimed[r]}')
print('ALL PASS' if ok else 'SOME FAIL')
