"""Check that the Section 4 quantities (alpha, beta, V, Q, H) reproduce C = V(1+Q/H) and 1 < H < 1/l^2."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf
from common5 import *
mp.dps = 80
worst = 0; hok = True
for r in (2, 3, 4):
    m, B = mB(r); c = mpf(2*(r-1))/r**2
    for x in [mpf(1)/9, mpf(1)/40, mpf(1)/500]:
        for w in [mpf(0), x, mpf(5)/18, 1/mpf(3) - x/2]:
            s = sval(r, x); u = s**m; l = 1-2*u; lam = 1-2*x
            J, D = JD(r, s); f = c*x*(1-x); g = 0 if m == 2 else 540*(x*(1-x)/27)**2
            al = 1+f+g; be = (f+2*g)*lam
            P = J*w + D; Yv = al*w + be
            Sm = partial(r, x, w, 1, m)
            worst = max(worst, abs(Sm - Yv))
            I = J-al; Ev = D-be
            V = P/Yv; Q = (I*w+Ev)/(c*u*(1-u)*(P+m*l))
            S = Ssum(r, x, w, 1)
            up, ap, bp = step(r, x, w, 1)
            R1p = S - ap; T1p = terms(r, up, ap, bp, 2)[1]; H = R1p/T1p
            C = G(r, levels(r, x, w, 1, 1), S, 0, 1)
            worst = max(worst, abs(C - V*(1+Q/H))/C)
            hok &= 1 < H < 1/l**2
print(f'max residual {float(worst):.1e}')
print('PASS S_m/b = alpha w + beta and C = V(1+Q/H)' if worst < mpf(10)**-60 else 'FAIL identity')
print('PASS 1 < H < 1/l^2' if hok else 'FAIL H bounds')
