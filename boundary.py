"""Reproduce the series divisions as exact rational-function identities.

Here x(s) is rational and has a simple zero at s=0. Therefore a remainder
is O(x**k) precisely when its order in s is at least k. The second
indeterminate y denotes either w (fixed) or rho (w = rho*x).
"""
from math import factorial as fac
from sympy import QQ
from sympy.polys.fields import field

K,s,y = field('s,y',QQ)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def vanishes(f, k, label):
    if f:
        n = min(i for i,j in f.numer)
        d = min(i for i,j in f.denom)
        require(n-d >= k, label)


def M(r,n):
    if r == 2:
        return (fac(2*n)//fac(n)**2)**3
    if r == 3:
        return fac(3*n)*fac(2*n)//fac(n)**5
    return fac(4*n)//fac(n)**4


def check(r):
    m = 3 if r == 3 else 2
    B = {2:64,3:108,4:256}[r]
    A = K(M(r,m))/M(r,1)
    require(A=={2:27,3:2800,4:105}[r], 'factorial quotient')
    x = 1-((1-s)/(1+(r-1)*s))**m
    u = s**m
    J = (1+(r-1)*s)**(1 if r==4 else 2)
    D = x*(1-x)*J.diff(s)/x.diff(s)
    require(D == {2:2*s*(1-s),3:4*s*(1-u)/(1+2*s),
                  4:3*s*(1-u)/(1+3*s)}[r], 'transformed constant')
    require(J*x*(1-x)*u.diff(s) == m*u*(1-u)*x.diff(s), 'derivative')
    v, vp = 4*x*(1-x)/B, 4*u*(1-u)/B
    t = (1-s)/(1+(r-1)*s)
    rhs = {2:t**3*((1+t)/2)**6, 3:t**8*((1+t+t**2)/3)**2*((1+2*t)/3)**6,
           4:t**3*(1+t)/2*((1+3*t)/4)**4}[r]
    require(v**m == vp*rhs, 'argument ratio')
    vanishes(u-(x/(r*m))**m,m+1,'leading transformed argument')

    def gamma(w):
        if r == 2:
            return 32*(w+3)/(27*(w+2))
        if r == 3:
            return 39*(w+4)/(16*(w+3))
        return 4*(w+3)/(3*(w+2))

    def factors(w):
        P = J*w+D
        def T(n):
            return M(r,n)*v**n*(w+n*(1-2*x))
        def new(n):
            return M(r,n)*vp**n*(P+n*m*(1-2*u))
        R = sum(T(n) for n in range(m,m+3))
        Rp = new(1)+new(2)
        Y = sum(T(n) for n in range(m))
        return R/(A*Rp), P/Y

    U,V = factors(y)
    vanishes(U-(1-gamma(y)*x),2,'fixed weight U')
    vanishes(V-1,m,'fixed weight V')
    U,V = factors(y*x)
    if r==2:
        u1,u2 = -K(16)/9,(512*y+1825)/1728
        v1 = 13/(4*(2*y+1))
        v2 = (52*y**2-88*y+125)/(16*(2*y+1)**2)
        rho, dx, slope = K(53)/128,-K(3209)/67392,-K(3209)/131072
        d0 = (53-128*y)/(36*(2*y+1))
    elif r==4:
        u1,u2 = -K(2),(256*y+1017)/768
        v1 = 39/(4*(8*y+3))
        v2 = 3*(832*y**2-1280*y+1509)/(64*(8*y+3)**2)
        rho, dx, slope = K(15)/64,-K(305)/3328,-K(915)/32768
        d0 = (15-64*y)/(4*(8*y+3))
    else:
        u1,u2 = -K(13)/4,(585*y+8888)/2160
        v1,v2 = K(0),1244/(27*(9*y+4))
    vanishes(U-(1+u1*x+u2*x**2),3,'scaled U')
    vanishes(V-(1+v1*x+v2*x**2),3,'scaled V')
    if m==2:
        require(d0 == u1+v1, 'linear difference')
        d1 = u2+v2+u1*v1+gamma(K(0))/(2*r)**2
        def at(f):
            return f.as_expr().subs(y.as_expr(),rho.as_expr())
        require(at(d0) == 0, 'critical ratio')
        require(at(d1) == dx.as_expr(), 'partial derivative')
        require(-at(d1)/at(d0.diff(y)) == slope.as_expr(), 'critical slope')
    else:
        require((u2+v2).as_expr().subs(y.as_expr(),0)==(K(469)/30).as_expr(),
                'cubic at zero')
    print('PASS  signature', r, 'differentiation, argument ratio and boundary expansion')


def run():
    for r in (2,3,4):
        check(r)


if __name__ == '__main__':
    run()
