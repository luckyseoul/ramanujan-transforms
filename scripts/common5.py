"""Shared helpers for checking v5 (signatures r = 2, 3, 4).
Setup from the note: T_n = M_n v^n (a + b n lam), v = z/B, z = 4x(1-x), lam = 1-2x,
S = a F + b x(1-x) F', F = 2F1(1/r, 1-1/r; 1; x)^2.
One step: t=(1-x)^(1/m), s=(1-t)/(1+(r-1)t), u=s^m, a+ = J a + D b, b+ = m b."""
from mpmath import mp, mpf, hyp2f1, root
from math import factorial, comb
PAR = {2: dict(m=2, B=64, P=(mpf(1)/2,)*3),
       3: dict(m=3, B=108, P=None),
       4: dict(m=2, B=256, P=None)}
def plist(r): return [mpf(1)/r, mpf(1)/2, 1-mpf(1)/r]
def Mexact(r, n):
    if r == 2: return comb(2*n, n)**3
    if r == 3: return factorial(3*n)*factorial(2*n)//factorial(n)**5
    if r == 4: return factorial(4*n)//factorial(n)**4
def mB(r): return PAR[r]['m'], PAR[r]['B']
def Ssum(r, x, a, b):
    p = mpf(1)/r; q = 1-p
    f = hyp2f1(p, q, 1, x); fp = p*q*hyp2f1(p+1, q+1, 2, x)
    return a*f*f + b*x*(1-x)*2*f*fp
def JD(r, s):
    if r == 2: return (1+s)**2, 2*s*(1-s)
    if r == 3: return (1+2*s)**2, 4*s*(1-s**3)/(1+2*s)
    if r == 4: return 1+3*s, 3*s*(1-s**2)/(1+3*s)
def tval(r, x):
    m, _ = mB(r); return root(1-x, m)
def sval(r, x):
    m, _ = mB(r); t = tval(r, x)
    return x/((1+(r-1)*t)*sum(t**i for i in range(m)))
def step(r, x, a, b):
    m, _ = mB(r); s = sval(r, x); J, D = JD(r, s)
    return s**m, J*a + D*b, m*b
def levels(r, x, a, b, K):
    L = [(x, a, b)]
    for _ in range(K): L.append(step(r, *L[-1]))
    return L
def Uratio(r, n):  # U_n/U_{n-1} divided by z
    pr = mpf(1)
    for p in plist(r): pr *= (n-1+p)
    return pr/mpf(n)**3
def terms(r, x, a, b, N):
    z = 4*x*(1-x); lam = 1-2*x; U = mpf(1); out = []
    for n in range(N):
        if n > 0: U = U*z*Uratio(r, n)
        out.append(U*(a+b*n*lam))
    return out
def partial(r, x, a, b, N): return sum(terms(r, x, a, b, N))
def E(r, lv, S, k, N):
    x, a, b = lv[k]; return abs(1/partial(r, x, a, b, N) - 1/S)
def G(r, lv, S, k, N):
    m, _ = mB(r)
    return (E(r, lv, S, k, m*N)/E(r, lv, S, k+1, N))**(mpf(1)/N)
def A(r, N):
    m, _ = mB(r); return mpf(Mexact(r, m*N))/Mexact(r, N)
