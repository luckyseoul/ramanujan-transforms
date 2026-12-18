"""Entry point for the computational supplement. Fails fast on discrepancies."""
from pathlib import Path
import boundary
import extremum
import cutoffs
import intervals
import numerical
import lemma_checks
import row30_check


def main():
    lemma_checks.run()
    print('Original region through x = 1/9')
    for r, right in extremum.core_domains.items():
        extremum.check(r, right=right)
    cutoffs.run()
    boundary.run()
    table = intervals.run()
    if Path(__file__).with_name('series.csv').read_text(encoding='utf-8') != table:
        raise ArithmeticError('series.csv differs from the regenerated table')
    print('PASS  all 25 rows match series.csv')
    numerical.run()
    row30_check.run()
    source = Path(__file__).with_name('ramanujan-transforms.tex').read_text(encoding='utf-8')
    for r in row30_check.SETUP:
        lo, hi = intervals.bracket(intervals.gain(r, row30_check.X, row30_check.W))
        if f'{r} & {lo} & {hi}' not in source:
            raise ArithmeticError(f'Theorem 2 printed enclosure for r={r}')
    print('PASS  all three minimum enclosures match Theorem 2')


if __name__ == '__main__':
    main()
