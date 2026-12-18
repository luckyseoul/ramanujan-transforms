"""Exact checks for the initial factorial ratios and one-term bounds."""
from fractions import Fraction as F
from math import factorial as fac
from pathlib import Path
from sympy import symbols, cancel, expand


def coefficient(r,n):
    if r == 2:
        return (fac(2*n)//fac(n)**2)**3
    if r == 3:
        return fac(3*n)*fac(2*n)//fac(n)**5
    return fac(4*n)//fac(n)**4


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def run():
    sources = {name: ''.join(Path(__file__).with_name(name).read_text(encoding='utf-8').split())
               for name in ('ramanujan-transforms.tex', 'ramanujan-transforms-v3.tex')}
    for r,m in [(2,2),(3,3),(4,2)]:
        a1 = F(coefficient(r,m),coefficient(r,1))
        a2 = F(coefficient(r,2*m),coefficient(r,2))
        ratio = a2/(a1*a1)
        for name, source in sources.items():
            require(f'{ratio}&r={r}' in source, f'{name}: Lemma 4 printed ratio for r={r}')
        require(ratio > (F(3) if r==3 else F(217,100)), 'required lower bound')
        print(f'PASS  Lemma 4, r={r}: h1/h0 = {ratio}')

    s = symbols('s')
    x = 4*s/(1+s)**2
    factored = (1+s)**2*(5+s-s**2)
    require(cancel((5*s+s**2-s**3)/x-factored/4)==0, 'factorization')
    # Compare the actual displayed polynomial with the symbolic expansion.
    coefficients = expand(factored).as_poly(s).all_coeffs()[::-1]
    require(coefficients == [5,11,6,-1,-1], 'expansion')
    for name, source in sources.items():
        require(r'\frac{5+11s+6s^2-s^3-s^4}4' in source.replace('}{4}', '}4'),
                f'{name}: Lemma 5 printed polynomial')
    t = F(1,32)
    upper = (1+t)**2*(5+t)/4
    require(upper < F(134,100), 'one-term bound')
    print(f'PASS  Lemma 5: coefficients {coefficients}, upper bound {upper} < 1.34')


if __name__ == '__main__':
    run()
