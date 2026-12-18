"""Entry point for the computational supplement. Fails fast on discrepancies."""
from pathlib import Path
import boundary
import extremum
import cutoffs
import intervals
import numerical
import lemma_checks


def main():
    lemma_checks.run()
    for r in (2,3,4):
        extremum.check(r)
    cutoffs.run()
    boundary.run()
    table = intervals.run()
    if Path(__file__).with_name('series.csv').read_text(encoding='utf-8') != table:
        raise ArithmeticError('series.csv differs from the regenerated table')
    print('PASS  all 25 rows match series.csv')
    numerical.run()


if __name__ == '__main__':
    main()
