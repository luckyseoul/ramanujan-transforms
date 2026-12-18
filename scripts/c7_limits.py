"""v5 Theorem 1 limits, the Stirling relation after Theorem 1, and Corollary 6."""
import sys; sys.path.insert(0, '.')
from mpmath import mp, mpf, sqrt
from common5 import *
mp.dps = 3000
ok = True
def chk(name, cond):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name)
for r in (2, 3, 4):
    m, B = mB(r); x = mpf(1)/20; w = mpf(1)/6
    lv = levels(r, x, w, 1, 4); S = Ssum(r, x, w, 1)
    xk, _, _ = lv[0]; xp = lv[1][0]
    d0 = ((4*xk*(1-xk))/B)**m/((4*xp*(1-xp))/B)
    lam, lamp = 1-2*xk, 1-2*xp
    rats = []
    for N in (20, 40, 80):
        ratio = E(r, lv, S, 0, m*N)/E(r, lv, S, 1, N)
        rats.append(ratio/((lamp/(m**mpf(1.5)*lam))*(B**(m-1)*d0)**N))
    print(f'  r={r}: E0,mN/E1,N divided by the predicted asymptotic, N=20,40,80: {[mp.nstr(q, 8) for q in rats]}')
    chk(f'r={r} Stirling relation (ratio -> 1)', abs(rats[-1]-1) < abs(rats[0]-1) and abs(rats[-1]-1) < 0.05)
    # k -> infinity: G_{k,N} -> A_N^(1/N)
    gk = [G(r, lv, S, k, 2) for k in range(3)]
    chk(f'r={r} G_k,2 approaches A_2^(1/2) from below as k grows', all(gk[i] < gk[i+1] < A(r, 2)**mpf(0.5) for i in range(2)))
    # Corollary 6 telescoping for j=2: (E_{k,m^2 N}/E_{k+2,N})^(1/N) = G_{k,mN}^m * G_{k+1,N}
    for N in (1, 2):
        lhs = (E(r, lv, S, 0, m*m*N)/E(r, lv, S, 2, N))**(mpf(1)/N)
        rhs = G(r, lv, S, 0, m*N)**m*G(r, lv, S, 1, N)
        chk(f'r={r} Corollary 6 telescoping j=2, N={N}', abs(lhs/rhs-1) < mpf(10)**-1000)
        chk(f'r={r} Corollary 6 bounds E0,m^2/E2,1 <= base < B^(m^2-1)', (E(r, lv, S, 0, m*m)/E(r, lv, S, 2, 1)) <= lhs < B**(m*m-1))
print('ALL PASS' if ok else 'SOME FAIL')
