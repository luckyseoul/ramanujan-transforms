"""Directed integer interval arithmetic and the data for rows 12 through 36."""
import csv
from io import StringIO
from fractions import Fraction as F
from math import isqrt

Q = 1 << 512


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def ceildiv(a, b):
    return -((-a)//b)


def root_floor(n, m):
    if m == 2:
        return isqrt(n)
    check(m == 3 and n >= 0, 'root domain')
    a, b = 0, 1 << ((n.bit_length()+2)//3)
    while a+1 < b:
        p = (a+b)//2
        if p**3 <= n:
            a = p
        else:
            b = p
    return a


class I:
    """Closed interval [lo/Q,hi/Q]. Do not mix different precisions."""
    def __init__(self, lo, hi):
        check(lo <= hi, 'interval order')
        self.lo, self.hi = lo, hi

    @staticmethod
    def lift(v):
        if isinstance(v, I):
            return v
        check(type(v) in (int, F), 'exact scalar required')
        a, b = v.numerator*Q, v.denominator
        return I(a//b, ceildiv(a, b))

    def __add__(self, y):
        y = I.lift(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self+(-I.lift(y))

    def __rsub__(self, y):
        return I.lift(y)+(-self)

    def __mul__(self, y):
        y = I.lift(y)
        v = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(v)//Q, ceildiv(max(v), Q))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = I.lift(y)
        check(y.lo > 0, 'positive denominator required')
        v = [(a*Q, b) for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(a//b for a,b in v), max(ceildiv(a,b) for a,b in v))

    def __rtruediv__(self, y):
        return I.lift(y)/self

    def root(self, m):
        check(self.lo >= 0, 'negative radicand')
        scale = Q**(m-1)
        return I(root_floor(self.lo*scale, m),
                 root_floor(self.hi*scale-1, m)+1 if self.hi else 0)


def lt(a, b):
    return I.lift(a).hi < I.lift(b).lo


def update(r, x, a, b):
    m = 3 if r == 3 else 2
    t = (1-x).root(m)
    s = (1-t)/(1+(r-1)*t)
    if r == 2:
        J, D = (1+s)*(1+s), 2*s*(1-s)
    elif r == 3:
        J, D = (1+2*s)*(1+2*s), 4*s*(1-s*s*s)/(1+2*s)
    else:
        J, D = 1+3*s, 3*s*(1-s*s)/(1+3*s)
    return s*s*(s if m == 3 else 1), J*a+D*b, m*b


def partial(r, x, a, b, n):
    z = 4*x*(1-x)
    check(lt(0,z) and lt(z,1), 'positive series required')
    total, h = I.lift(0), I.lift(1)
    for k in range(n):
        total += h*(a+k*b*(1-2*x))
        h = h*z*((r*k+1)*(2*k+1)*(r*k+r-1))/(2*r*r*(k+1)**3)
    return total, h*(a+n*b*(1-2*x)), z


def enclosure(r, x, a, b, n):
    S, T, z = partial(r,x,a,b,n)
    return I((1/(S+T/(1-z))).lo, (1/(S+T)).hi)


def gain(r, x, w):
    b = I.lift(1)
    lim = enclosure(r,x,w,b,128)
    old = 1/partial(r,x,w,b,3 if r == 3 else 2)[0]
    new = 1/update(r,x,w,b)[1]
    return (old-lim)/(new-lim)


def bracket(v):
    unit = 10**15
    a, b = v.lo*unit, v.hi*unit
    n = a//Q
    check(n*Q < a <= b < (n+1)*Q, 'decimal bracket failed')
    return tuple(f'{j//unit}.{j%unit:015d}' for j in (n,n+1))


def deep_errors():
    global Q
    previous, Q = Q, 1 << 4800
    try:
        root2, root29 = I.lift(2).root(2), I.lift(29).root(2)
        a, b = 2206*root2/9801, root2*root29
        x = 1/(19602*(9801+1820*root29))
        for k in range(1,8):
            x,a,b = update(4,x,a,b)
            if k < 6:
                continue
            n,shift,lower = (2,1328,231649) if k == 6 else (1,1330,220618)
            err = 1/partial(4,x,a,b,n)[0]-enclosure(4,x,a,b,n)
            check(lower*Q < err.lo*10**shift <= err.hi*10**shift < (lower+1)*Q,
                  f'error at level {k}')
            print(f'PASS  {lower} < 10^{shift} E({k},{n}) < {lower+1}')
    finally:
        Q = previous


# (z, eta), in the order of Table 1 in Milla and Chen, starting at 12.
inputs = [
    (F(-1,4),F(3,20)),(F(-1,324),F(23,260)),(F(-1,777924),F(1123,21460)),
    (F(-256,3969),F(8,65)),(F(-1,48),F(3,28)),(F(-1,25920),F(41,644)),
    (F(32,81),F(1,7)),(F(1,9),F(1,8)),(F(1,81),F(1,10)),
    (F(1,2401),F(3,40)),(F(1,9801),F(19,280)),(F(1,99**4),F(1103,26390)),
    (F(-1,16),F(7,51)),(F(-1,1024),F(53,615)),(F(-1,250000),F(827,14151)),
    (F(-9,16),F(1,5)),(F(-1,80),F(1,9)),(F(-1,3024),F(13,165)),
    (F(1,2),F(1,6)),(F(2,27),F(2,15)),(F(4,125),F(4,33)),
    (F(-1),F(1,4)),(F(-1,8),F(1,6)),(F(1,4),F(1,6)),(F(1,64),F(5,42))]


def interior(r, x, w):
    return (lt(0,x) and lt(x,F(1,9)) and lt(x if r!=3 else 0,w)
            and lt(w,F(1,3)-x/2))


def table():
    stream = StringIO()
    out = csv.writer(stream, lineterminator=chr(10))
    out.writerow(['row','signature','degree','z','eta','gain_as_k_increases',
                  'attainment','infimum_lower','infimum_upper','interval_type'])
    targets = {35:'25.005212023760140',31:'2634.655875251651084',23:'104.999999457193579'}
    counts = [0,0,0]
    for i,(z,eta) in enumerate(inputs,12):
        r = 4 if i < 24 else 3 if i < 33 else 2
        m = 3 if r == 3 else 2
        lam = I.lift(1-z).root(2)
        x, w = (1-lam)/2, lam*eta
        u,P,_ = update(r,x,w,I.lift(1))
        if z > 0:
            if i == 18:
                check(1-z == F(7,9)**2 and eta*F(7,9)==F(1,9), i)
            elif i == 30:
                d = F(27,216**3)/(u*(1-u))
                check(interior(r,u,P/m) and lt(w/3,P/m) and lt(P/m,F(1,10))
                      and lt(F(1,3),d) and lt(d,F(1,2))
                      and lt(F(11,625)**3,u) and lt(u,F(1,50)**3), i)
            else:
                check(interior(r,x,w),i)
            mode, attainment = 'increasing','k=0 N=1'
            limits = bracket(gain(r,x,w))
            counts[0] += 1
        elif m == 2:
            X = -x
            check(-z <= 1 and lt(3*X/2,w) and lt(w,F(3,8)) and interior(r,u,P/m),i)
            if i == 33:
                check(lt(F(47,1000)**2,u) and lt(u,F(471,10000)**2)
                      and lt(F(22,100),P) and lt(P,F(224,1000))
                      and lt(P/(w*F(3,8)),F(17,10)),i)
            else:
                check(lt(2*X,w) and lt(w,F(1,5)) and lt(X,F(1,16)) and -z <= F(1,4),i)
            mode, attainment = 'one drop then increasing','k=1 N=1'
            limits = bracket(gain(r,u,P/m))
            counts[1] += 1
        else:
            if i == 27:
                check(1-z == F(5,4)**2 and eta*F(5,4)==F(1,4),i)
            else:
                check(lt(-x,F(1,8)) and lt(-2*x,w) and lt(w,F(1,4)),i)
            mode, attainment = 'decreasing','limit only N=1'
            limits = ('2800','2800')
            counts[2] += 1
        if i in targets:
            check(limits[0] == targets[i], i)
        out.writerow([i,r,m,z,eta,mode,attainment,*limits,
                      'exact' if limits[0] == limits[1] else 'open'])
    check(counts == [11,8,6],'row totals')
    print('PASS  row hypotheses and infima: 11 increasing, 8 one drop, 6 decreasing')
    return stream.getvalue()


def run():
    expected = {2:'23.656616493089645',3:'1976.307604772334477',4:'88.472385948642275'}
    for r in expected:
        a,b = bracket(gain(r,I.lift(F(1,9)),I.lift(F(5,18))))
        check(a == expected[r], f'corner for r={r}')
        print(f'PASS  {a} < C(*,{r}) < {b}')
    deep_errors()
    return table()


if __name__ == '__main__':
    print(run(),end='')
