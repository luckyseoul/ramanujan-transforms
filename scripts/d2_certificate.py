"""Independent rebuild of the v7 sign certificate through z = 1/2.

Test all 71 expressions from Sections 4.2–4.4 on 0 < s <= s_b via
(1+Y)^d f(s_b Y/(1+Y)). The larger intervals include the v6 region.
"""
import sys
import sympy as sp
s, Y, t = sp.symbols('s Y t')
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
def cert(expr, R):
    num, den = sp.fraction(sp.cancel(sp.together(expr)))
    pn, pd = sp.Poly(num, s), sp.Poly(den, s)
    if pd.eval(R) < 0: pn, pd = -pn, -pd
    res = True
    for p in (pn, pd):
        d = p.degree(); cs = p.all_coeffs()[::-1]
        q = sp.Poly(sum(cs[i]*(R*Y)**i*(1+Y)**(d-i) for i in range(d+1)), Y)
        co = q.all_coeffs()
        # A degree drop would mean p(R) = 0 at the included right endpoint.
        res &= q.degree() == d and all(c >= 0 for c in co) and co[0] > 0
    return res, max(pn.degree(), pd.degree())
SB = {2: sp.Rational(40, 1000), 3: sp.Rational(18, 1000), 4: sp.Rational(21, 1000)}
CAP = (2 - sp.sqrt(2))/4
CLAIM = {2: [16, 16, 32, 7, 8, 25], 3: [37, 43, 70, 13, 19, 52], 4: [17, 42, 32, 9, 9, 27]}
rows = ['row 1 (I, delta, q0-e, limit, F-(h))', 'row 2 (separation)', "row 3 (4.3 signs)",
        'row 4 (coefficients of A)', 'row 5 (coefficients of B)', 'row 6 (coefficients of D)']
total = 0
RS = [int(a) for a in sys.argv[1:]] or [2, 3, 4]
for r in RS:
    m = 2 if r != 3 else 3; R = SB[r]
    x = sp.cancel(1 - ((1-s)/(1+(r-1)*s))**m)
    xb = x.subs(s, R)
    # x < 5/31 gives the strict separation sqrt(5x(1+x)) > 6x.
    chk(f'r={r}: (2-sqrt(2))/4 < x(s_b) = {xb} < 5/31',
        CAP < xb < sp.Rational(5, 31))
    lam = 1-2*x; u = s**m; l = 1-2*u; Z = 4*u*(1-u)
    J = {2: (1+s)**2, 3: (1+2*s)**2, 4: 1+3*s}[r]
    D = {2: 2*s*(1-s), 3: 4*s*(1-s**3)/(1+2*s), 4: 3*s*(1-s**2)/(1+3*s)}[r]
    c = sp.Rational(2*(r-1), r*r); f = c*x*(1-x)
    g = 0 if m == 2 else 540*(x*(1-x)/27)**2
    al = 1+f+g; be = (f+2*g)*lam
    I = J-al; y = be/al; p = D/J; e = (D-be)/I; de = p-y
    j = m*l/J; q0 = p+j; q1 = p+j/l**2; Tm = J*c*u*(1-u)/l**2
    h = 3*x if r == 3 else 5*x
    Fm = lambda w: de*(w+q1)*(w+e) - (q1-e)*(w+p)*(w+y)
    Fp = lambda w: (q0-e)*(w+p)*(w+y) - de*(w+q0)*(w+e+(Tm/I)*(w+q1))
    W = sp.Symbol('W')
    tests = [[('I', I), ('delta', de), ('q0-e', q0-e), ('I(q0-e)/(I+Tmax)-delta', I*(q0-e)/(I+Tm)-de), ('F-(h)', Fm(h))]]
    vs2 = 5*x*(1+x)
    if r == 3:
        tests.append([('F+(5x)', Fp(5*x))])
    else:
        F = Fm if r == 2 else Fp   # quadratic in w: coefficients from values at w = 0, 1, -1
        f0, f1, fm1 = [sp.cancel(sp.together(F(sp.Integer(k)))) for k in (0, 1, -1)]
        a0 = f0; a1 = sp.cancel((f1-fm1)/2); a2 = sp.cancel((f1+fm1)/2-f0)
        chk(f'r={r}: F is quadratic in w (checked at w=2)', sp.cancel(sp.together(F(sp.Integer(2))) - (a0+2*a1+4*a2)) == 0)
        A = a0 + a2*vs2
        tests.append([('a1', a1), ('A+6x a1', A+6*x*a1)] if r == 2 else [('A', A), ('A^2-v*^2 a1^2', A**2-vs2*a1**2)])
    d_ = lambda ex: sp.diff(ex, s)
    L = d_(p)+d_(j)/l**2; U = d_(p)+d_(j)+j*d_(Z)*(1+Z)/l**6
    M = L/(h+q0); H1 = d_(I)/I+d_(e)/(h+e); H2 = d_(Z)/Z+M
    Bs = d_(I)/I - d_(de)/de + d_(y)/(h+y) + d_(p)/(h+p) - M + (U-d_(e))/(q0-e)
    tests.append([('-L', -L), ("U-e'", U-d_(e)), ("y'", d_(y)), ("p'", d_(p)), ("-e'", -d_(e)), ('H1-B*', H1-Bs), ('H2-B*', H2-Bs)])
    ell = 0 if r == 3 else x; Wx = sp.Rational(1, 3)-x/2
    P_t = J*(ell+t*Wx) + D*(1+t); Y_t = al*(ell+t*Wx) + be*(1+t)
    N_t = P_t + m*l*(1+t); B_t = c*u*(1-u)*N_t; A_t = P_t*(P_t-Y_t); D_t = Y_t*B_t
    Apol = d_(Z*l)*N_t - Z*l*d_(N_t)
    Bpol = d_(P_t)*Y_t - P_t*d_(Y_t)
    Dpol = A_t*d_(D_t) - d_(A_t)*D_t - Bpol*B_t**2/l**2
    for name, pol, deg in (('A', Apol, 1), ('B', Bpol, 2), ('D', Dpol, 4)):
        # coefficients in t by exact interpolation at t = 0..deg, checked at two extra nodes
        vals = [sp.cancel(sp.together(pol.subs(t, k))) for k in range(deg+3)]
        cof = []
        lag = sp.interpolate([(k, sp.Symbol(f'v{k}')) for k in range(deg+1)], t)
        lp = sp.Poly(lag, t)
        cof = [sp.cancel(lp.coeff_monomial(t**k).subs({sp.Symbol(f'v{i}'): vals[i] for i in range(deg+1)})) for k in range(deg+1)]
        extra_ok = all(sp.cancel(sum(cof[k]*sp.Integer(n)**k for k in range(deg+1)) - vals[n]) == 0 for n in (deg+1, deg+2))
        chk(f'r={r}: {name} is a polynomial of degree {deg} in t (checked at two extra nodes)', extra_ok and cof[deg] != 0)
        tests.append([(f'[t^{k}]{name}', cof[k]) for k in range(deg+1)])
    nfun = sum(len(rw) for rw in tests); total += nfun
    for ri, rw in enumerate(tests):
        maxd = 0; allok = True
        for name, ex in rw:
            res, dg = cert(ex, R); maxd = max(maxd, dg); allok &= res
            if not res: print(f'   r={r} {name}: FAILS', flush=True)
        chk(f'r={r} {rows[ri]}: {len(rw)} positive on (0, {R}]; max degree {maxd} (paper {CLAIM[r][ri]})',
            allok and maxd == CLAIM[r][ri])
    print(f'   r={r}: {nfun} functions', flush=True)
if RS == [2, 3, 4]: chk(f'total functions {total} (paper 71)', total == 71)
print('ALL PASS' if ok else 'SOME FAIL')
if not ok:
    sys.exit(1)
