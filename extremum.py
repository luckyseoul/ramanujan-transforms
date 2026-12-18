"""Exact sign checks for the extremal parameters. Requires SymPy."""
from math import comb
from fractions import Fraction as F
from sympy import QQ
from sympy.polys.rings import ring
from sympy.polys.fields import field

K, s = field('s', QQ)
R,t = ring("t", K)
core_domains = {2:F(30,1000),3:F(14,1000),4:F(15,1000)}
domains = {2:F(40,1000),3:F(18,1000),4:F(21,1000)}


def coefficients(p, lo, hi):
    """Coefficients of (1+Y)^deg(p) p((lo+hi*Y)/(1+Y))."""
    a = [F(int(z.numerator), int(z.denominator)) for z in (p.get((i,),0) for i in range(p.degree()+1))]
    n = len(a)-1
    # Homogeneous Horner evaluation in exact rational arithmetic.
    v = [a[n]]
    for j in range(1,n+1):
        v = [(v[i]*lo if i<j else 0) + (v[i-1]*hi if i else 0)
             + comb(j,i)*a[n-j] for i in range(j+1)]
    return v


def certify(name, f, interval):
    lo,hi = interval
    p,q = f.numer, f.denom
    a,b = coefficients(p,lo,hi), coefficients(q,lo,hi)
    sign = 1 if b[-1]>0 else -1
    for c in (a,b):
        if not (all(sign*v>=0 for v in c) and sign*c[-1]>0
                and (lo==0 or sign*c[0]>0)):
            raise ArithmeticError(f'{name}: failed coefficient sign check')
    return max(p.degree(),q.degree())


def derivative(f):
    """Coefficientwise derivative of a polynomial in the fixed parameter t."""
    return R.from_dict({k:a.diff(s) for k,a in f.items()})


def check(r, right=None):
    if right is None:
        right = domains[r]
    m = 3 if r == 3 else 2
    x = 1-((1-s)/(1+(r-1)*s))**m
    u = s**m
    J = (1+(r-1)*s)**(1 if r==4 else 2)
    D = x*(1-x)*J.diff(s)/x.diff(s)
    l,Z = 1-2*u,4*u*(1-u)
    c = K(2*(r-1))/r**2
    f = c*x*(1-x)
    g = 540*(x*(1-x)/27)**2 if r==3 else K(0)
    alpha,beta = 1+f+g,(f+2*g)*(1-2*x)
    I = J-alpha
    y,p,e = beta/alpha,D/J,(D-beta)/I
    delta = p-y
    j = m*l/J
    q0,q1 = p+j,p+j/l**2
    T1 = J*c*u*(1-u)/l**2
    h = (3 if r==3 else 5)*x
    if 1-((1-right)/(1+(r-1)*right))**m <= F(1,9):
        raise ArithmeticError('coordinate interval too small')

    def minus(w):
        return delta*(w+q1)*(w+e)-(q1-e)*(w+p)*(w+y)

    def plus(w):
        return (q0-e)*(w+p)*(w+y)-delta*(w+q0)*(w+e+T1/I*(w+q1))

    groups = {}
    groups['order'] = [I,delta,q0-e,(q0-e)*I/(I+T1)-delta,minus(h)]
    if r==3:
        groups['separation'] = [plus(5*x)]
    else:
        poly = minus if r==2 else plus
        c0 = poly(0)
        c1 = (poly(1)-poly(-1))/2
        c2 = poly(1)-c0-c1
        omega2 = 5*x*(1+x)
        A = c0+c2*omega2
        groups['separation'] = ([c1,A+6*x*c1] if r==2 else
                                [A,A**2-omega2*c1**2])

    low = p.diff(s)+j.diff(s)/l**2
    high = p.diff(s)+j.diff(s)+j*Z.diff(s)*(1+Z)/l**6
    M = low/(h+q0)
    H1 = I.diff(s)/I+e.diff(s)/(h+e)
    H2 = Z.diff(s)/Z+M
    U = (I.diff(s)/I-delta.diff(s)/delta+y.diff(s)/(h+y)+p.diff(s)/(h+p)
         -M+(high-e.diff(s))/(q0-e))
    groups['movement'] = [-low,high-e.diff(s),y.diff(s),p.diff(s),-e.diff(s),
                          H1-U,H2-U]

    L = x if m==2 else K(0)
    W = K(1)/3-x/2
    w = R(L)+t*W
    P = w*J+(1+t)*D
    Y = w*alpha+(1+t)*beta
    N = P+(1+t)*(m*l)
    B = N*(c*u*(1-u))
    A = P*(P-Y)
    F0 = Y*B
    V = derivative(P)*Y-P*derivative(Y)
    polynomials = [N*((Z*l).diff(s))-derivative(N)*(Z*l), V,
                   A*derivative(F0)-derivative(A)*F0-V*B**2*(1/l**2)]
    for k,(poly,n) in enumerate(zip(polynomials,[1,2,4]),1):
        if poly.degree()!=n:
            raise ArithmeticError('unexpected degree in t')
        groups['path'+str(k)] = [poly.get((i,),K(0)) for i in range(n+1)]

    count = 0
    degrees = []
    for name,fs in groups.items():
        degrees.append(max(certify(name+str(i),v,(F(0),right)) for i,v in enumerate(fs)))
        count += len(fs)
    print(f'PASS  signature {r}: {count} signs, maximum degrees {degrees}')


if __name__ == '__main__':
    for signature in domains:
        check(signature)
