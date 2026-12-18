"""Independent floating point cross-checks. No sign certificate uses this file."""
from fractions import Fraction
from pathlib import Path
import csv
from mpmath import mp


def decimal(s):
    f = Fraction(s)
    return mp.mpf(f.numerator)/f.denominator


def transform(r,x,w):
    # The rationalized numerator avoids cancellation at deep levels.
    t = mp.root(1-x,3 if r==3 else 2)
    if r == 2:
        s = x/(1+t)**2
        return s**2, ((1+s)**2*w+2*s*(1-s))/2
    if r == 3:
        s = x/((1+t+t*t)*(1+2*t))
        return s**3, ((1+2*s)**2*w+4*s*(1-s**3)/(1+2*s))/3
    s = x/((1+t)*(1+3*t))
    return s**2, ((1+3*s)*w+3*s*(1-s*s)/(1+3*s))/2


def term(r,x,w,n):
    f = mp.factorial
    if r == 2:
        c = mp.binomial(2*n,n)**3
    elif r == 3:
        c = f(3*n)*f(2*n)/f(n)**5
    else:
        c = f(4*n)/f(n)**4
    return c*(4*x*(1-x)/{2:64,3:108,4:256}[r])**n*(w+n*(1-2*x))


def relative_tail(r,x,w,n):
    """Return R_n/S_n, with the tail evaluated by its shifted 5F4."""
    z = 4*x*(1-x)
    p,h = mp.mpf(1)/r,w/(1-2*x)
    H = mp.hyper([1,n+p,n+mp.mpf('.5'),n+1-p,n+1+h],
                 [n+1,n+1,n+1,n+h],z)
    return term(r,x,w,n)*H/mp.fsum(term(r,x,w,j) for j in range(n))


def run():
    count = 0
    with mp.workdps(110), Path(__file__).with_name('series.csv').open() as stream:
        for row in csv.DictReader(stream):
            r, m = int(row['signature']), int(row['degree'])
            z = decimal(row['z'])
            w = mp.sqrt(1-z)*decimal(row['eta'])
            x = (1-mp.sqrt(1-z))/2
            previous = None
            first = []
            for k in range(3):
                u,wp = transform(r,x,w)
                g = [mp.root(abs(relative_tail(r,x,w,m*n)/relative_tail(r,u,wp,n)),n)
                     for n in range(1,6)]
                if any(b <= a for a,b in zip(g,g[1:])):
                    raise ArithmeticError(('length',row['row'],k))
                if previous:
                    dec = z < 0 and (m == 3 or k == 1)
                    if any((b >= a if dec else b <= a) for a,b in zip(previous,g)):
                        raise ArithmeticError(('level',row['row'],k))
                first.append(g[0])
                count += len(g)
                x,w,previous = u,wp,g
            low = decimal(row['infimum_lower'])
            high = decimal(row['infimum_upper'])
            if not (low < min(first) and (low==high or min(first)<high)):
                raise ArithmeticError(('decimal check',row['row']))
    if count != 375:
        raise ArithmeticError('grid size')
    print('PASS  375 floating point comparisons at 110 decimal digits')


if __name__ == '__main__':
    run()
