"""Verify the constants for the row 30 extension through z = 1/2.

Run python3 row30_check.py beside extremum.py, intervals.py and series.csv.
The proof for all k and N is in the manuscript. Here we certify the sign tests,
endpoint bounds, and the eleven positive entries of the table.
"""
import csv
from fractions import Fraction as F
from pathlib import Path

import extremum
from intervals import I, bracket, check, enclosure, gain, lt, partial, positive_region, update

X = (2 - I.lift(2).root(2)) / 4
LEFT = I.lift(F(1, 9))
ONE = I.lift(1)
W = F(1, 3) - X / 2
# r: (m, B, A_1, s_b, expected lower endpoint of the new minimum)
SETUP = {
    2: (2, 64, 27, F(40, 1000), '23.162194457901112'),
    3: (3, 108, 2800, F(18, 1000), '1785.502367103527961'),
    4: (2, 256, 105, F(21, 1000), '85.124220309824571'),
}


def inside(a, value, b, label):
    check(lt(a, value) and lt(value, b), label)


def report(label, value, expected=None):
    lo, hi = bracket(value)
    if expected is not None:
        check(lo == expected, (label, lo))
    print('PASS ', lo, '<', label, '<', hi)


def endpoints(r):
    m, B, A, sb, expected = SETUP[r]
    x_b = 1 - ((1 - sb) / (1 + (r - 1) * sb)) ** m
    inside(X, x_b, F(5, 31), 'coordinate coverage')
    # On 0 < s < sb, the explicit formulas give D < c*s and J <= J(sb).
    c = {2: 2, 3: 4, 4: 3}[r]
    check(sb**m <= F(1, 625) and c * sb < F(1, 10), 'bounds for u and D')
    check((1 + (r - 1) * sb)**(1 if r == 4 else 2) < F(11, 10), 'J')
    check(extremum.domains[r] == sb, 'certificate endpoint')
    extremum.check(r)

    low = F(47, 100) if r == 3 else F(59, 100)
    high = F(58, 100) if r == 3 else F(71, 100)
    bound = F(78, 100) if r == 3 else F(93, 100)
    for x in (LEFT, X):
        w = I.lift(0) if r == 3 else x
        u, P, _ = update(r, x, w, ONE)
        inside(0, u, F(1, 625), 'u')
        v = 4 * x * (1 - x) / B
        d = v * v * (v if m == 3 else 1) * B / (4 * u * (1 - u))
        inside(low, d, high, 'd')
        if x is LEFT:
            inside(0, gain(r, x, w) / A, bound, 'maximum initial B')
        else:
            inside(1, P / partial(r, x, w, ONE, m)[0], F(31, 25), 'maximum V1')
    check(bound / low < F(5, 3), 'K1')
    report('minimum r=' + str(r), gain(r, X, W), expected)


def constants():
    inside(LEFT, X, F(5, 31), 'quadratic separation')
    inside(0, W, F(5, 18), 'allowed endpoint')
    check(F(5, 18) * F(11, 10) + F(1, 10) < F(41, 100), 'P')
    check(F(41, 200) < F(1, 3) - F(1, 1250), 'entry upper weight')
    check(F(1, 18) > F(1, 625), 'entry lower weight')
    check(2 * F(7, 10) / (2 + F(41, 100)) > F(1, 2), 'L lower')
    check(1 - 2 * (F(1, 9) - F(1, 625)) / (1 + F(5, 72)) < F(4, 5),
          'L upper for N >= 2')
    check(lt(F(5, 36) * (I.lift(2).root(2) - 1), F(3, 50)), 'p-q')
    check(27 * F(47, 100) * F(1, 2) * (1 - F(4, 625)) > 1, 'tail order')
    check(max(F(9, 32), F(27, 91)) < F(3, 10), 'R_m/S_m')
    # exp(3/20) <= 1/(1-3/20) by the exponential series.
    check(1 / (1 - F(3, 20)) < F(6, 5), 'power of V')
    check(2 * F(4, 5) * F(43, 40) == F(43, 25), 'K for N >= 2')
    check(F(71, 100)**2 * F(43, 25) < F(94, 100)**2, 'B at level zero')
    check(F(94, 100) < 1 - F(9, 625), 'B at level one')
    check(1 - F(3, 2) * F(4, 625) > F(99, 100), 'transformed H ratio')
    check(min(F(42875, 19683), F(187187, 50000), F(143, 63)) > F(217, 100),
          'factorial ratios')
    check(max(F(5, 3) * F(31, 25), F(43, 25) * F(6, 5))
          < F(207, 100) < F(217, 100) * F(97, 100) * F(99, 100), 'equation (19)')
    print('PASS  rational comparisons for both indices')


def positive_inputs():
    # lambda = sqrt(1-z), w = eta*lambda, W = 1/12 + lambda/4.
    # Square only nonnegative sides, keeping the equality in row 18 exact.
    with Path(__file__).with_name('series.csv').open(encoding='utf-8', newline='') as f:
        rows = [line for line in csv.DictReader(f) if F(line['z']) > 0]
    check([int(line['row']) for line in rows] ==
          [18, 19, 20, 21, 22, 23, 30, 31, 32, 35, 36], 'positive rows')
    for line in rows:
        r, z, eta = int(line['signature']), F(line['z']), F(line['eta'])
        check(positive_region(r, z, eta), line['row'])
        if line['row'] == '18':
            check(1-z == F(7,9)**2 and eta*F(7,9) == F(1,9), 'row 18 equality')
    check(not positive_region(3, F(1,2) + F(1,10**30), F(1,6)), 'above z limit')
    check(not positive_region(4, F(32,81), F(1,7) - F(1,10**30)), 'below w limit')
    check(not positive_region(3, F(1,2), F(1,2)), 'above w limit')
    print('PASS  all 11 positive rows satisfy the extended region')
    return next(line for line in rows if line['row'] == '30')


def row30(row):
    check((row['signature'], row['degree'], row['z'], row['eta']) ==
          ('3', '3', '1/2', '1/6'), 'row 30 inputs')
    x, w = X, (1 - 2 * X) / 6
    inside(0, w, W, 'row 30 weight')
    u, P, b = update(3, x, w, ONE)
    inside(0, u, LEFT, 'row 30 entry x')
    inside(0, P / b, F(1, 3) - u / 2, 'row 30 entry w')
    report('x_1', u)
    report('w_1', P / b)
    first = gain(3, x, w)
    check(bracket(first) == (row['infimum_lower'], row['infimum_upper']), 'row 30 data')
    limit = enclosure(3, x, w, ONE, 128)
    before = 1 / partial(3, x, w, ONE, 6)[0] - limit
    after = 1 / partial(3, u, P, b, 2)[0] - limit
    second = (before / after).root(2)
    next_level = gain(3, u, P / b)
    old = gain(3, LEFT, I.lift(F(5, 18)))
    report('G(0,1)', first)
    report('G(0,2)', second, '2997.752562854702364')
    report('G(1,1)', next_level, '2799.949412725018653')
    report('cubic minimum at cutoff 1/9', old)
    report('percentage below cubic minimum at cutoff 1/9', 100 * (1 - first / old))
    inside(gain(3, X, W), first, old, 'row 30 and the two minima')
    check(lt(old, second) and lt(old, next_level), 'two neighbors')


def run():
    print('Extension through z = 1/2')
    constants()
    for signature in SETUP:
        endpoints(signature)
    row30(positive_inputs())


if __name__ == '__main__':
    run()
