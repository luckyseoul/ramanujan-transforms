"""Certify the crossings and sample weights by directed integer intervals."""
from fractions import Fraction as F
from intervals import I, update, check, lt


def balance(r,x,w):
    """Return an interval for the balance ratio in Section 4."""
    m = 3 if r==3 else 2
    x,w = I.lift(x), I.lift(w)
    u,D,_ = update(r,x,I.lift(0),I.lift(1))
    J = update(r,x,I.lift(1),I.lift(0))[1]
    l,Z = 1-2*u,4*u*(1-u)
    f = 2*(r-1)*x*(1-x)/(r*r)
    g = 540*x*x*(1-x)*(1-x)/(27**2) if r==3 else I.lift(0)
    alpha,beta = 1+f+g,(f+2*g)*(1-2*x)
    gap = J-alpha
    y,p,e = beta/alpha,D/J,(D-beta)/gap
    # Sum the zeroth and first moments through n=24. Enclose
    # the remaining terms by replacing each next ratio with Z.
    z0,z1,U = I.lift(0),I.lift(0),I.lift(1)
    for n in range(1,26):
        k = n-1
        U = U*Z*((r*k+1)*(2*k+1)*(r*k+r-1))/(2*r*r*n**3)
        if n < 25:
            z0,z1 = z0+U,z1+n*U
    z0 = I(z0.lo,(z0+U/(1-Z)).hi)
    z1 = I(z1.lo,(z1+U*(25+Z/(1-Z))/(1-Z)).hi)
    T = J*z0
    q = p+m*l*(z1/z0)/J
    return gap*(q-e)*(w+p)*(w+y)/((p-y)*(w+q)*(gap*(w+e)+T*(w+q)))


def run():
    # Each string supplies the lower endpoint of a width 10^-12 interval.
    rows = {2:('0.015421381465','1.029833327663'),
            3:('0.077321922945','0.418374305934'),
            4:('0.023046465356','0.771976057180')}
    step = F(1,10**12)
    for r,(start,weight) in rows.items():
        a = F(start)
        W = lambda t: F(1,3)-t/2
        check(lt(1,balance(r,a,W(a))) and lt(balance(r,a+step,W(a+step)),1),
              f'transition in signature {r}')
        x,b = F(1,9),F(weight)
        check(lt(balance(r,x,b),1) and lt(1,balance(r,x,b+step)),
              f'weight in signature {r}')
        print(f'PASS  r={r}: cutoff {start} and weight {weight}, lower ends, width 1e-12')
    x,b = F(1,20),F('0.192270997788')
    check(lt(balance(3,x,b),1) and lt(1,balance(3,x,b+step)), 'cubic counterexample')
    print('PASS  x=1/20: 0.192270997788 < cubic weight < 0.192270997789')


if __name__ == '__main__':
    run()
