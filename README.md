# Sharp truncation error bounds for quadratic and cubic transforms of Ramanujan-type series

Unpublished draft preprint, 18 December 2026 · Nicholas Perry ([ORCID 0009-0006-4412-4445](https://orcid.org/0009-0006-4412-4445)), independent researcher, Council Bluffs, Iowa · [PDF](ramanujan-transforms.pdf) · [LaTeX source](ramanujan-transforms.tex)

**Unpublished draft preprint. Not peer reviewed and not yet posted to any archive.**

## Credit

The series go back to Srinivasa Ramanujan (*Modular equations and approximations to π*, 1914). The quadratic and cubic transformations used here are those of Ramanujan's theories of elliptic functions to alternative bases, proved by Bruce Berndt, S. Bhargava and Frank Garvan (Trans. AMS, 1995); the cubic one is the counterpart of Jacobi's identity found by Jonathan and Peter Borwein (Trans. AMS, 1991). Jesús Guillera showed how iterations of this kind come from weighted hypergeometric identities (Integral Transforms Spec. Funct., 2016). Remainders of Ramanujan-type series were studied by Xue-Feng Han and Chao-Ping Chen (Expo. Math., 2022), by Lorenz Milla (Ramanujan J., 2022) and by Lorenz Milla and Chao-Ping Chen (J. Math. Anal. Appl., 2025), whose Table 1 supplies the twenty-five formulas of §7; the rational series of signature four are also in Heng Huat Chan and Shaun Cooper (Math. Proc. Cambridge Philos. Soc., 2012). This note merely completes the last elements of their work: it compares the error before and after one transformation when the number of terms is divided by the degree of the transformation, and finds the exact worst case for each of the three transformations.

## Key findings

1. **One transformation beats twice the terms by a factor of almost 105 per kept term.** For Ramanujan's 1103 + 26390n series, one quadratic transformation followed by N terms is more accurate than 2N terms of the original series by a factor of at least 104.999999457^N. So 100^N is a valid factor for every N, while 105^N already fails at N = 1. Repeating the transformation compounds this: six transformations and two terms give π to 1,323 digits.

   ![Correct digits of pi from the 1103 series after k transformations](figures/pi_digits.png)

2. **A floor that holds for every admissible start.** Over all starting values 0 < x ≤ 1/9 with weight a/b up to 1/3 − x/2 (and at least x in the two quadratic signatures), the first gain is never below **23.66** (signature 2), **88.47** (signature 4) or **1976.3** (signature 3). All three floors are reached at the same corner, x = 1/9 and a/b = 5/18, and everywhere else in the region the gain is higher.

   ![First gain over the admissible region, relative to the worst case](figures/gain_map.png)

3. **Why the same corner wins.** For each x there is one best weight in each signature, and the three are strictly ordered: 3x < ω₃ < 5x < ω₄ < √(5x(1+x)) < ω₂. They hit the weight limit at τ₂ ≈ 0.0154, τ₄ ≈ 0.0230 and τ₃ ≈ 0.0773, so once x may go past 0.0773 all three minima sit on the limit at the largest x. The proof rests on 71 exact polynomial sign checks.

   ![Minimizing weights against the cutoff](figures/fig1_weights.png)

4. **The gain only grows.** On an explicit region of starting values the gain per kept term increases with both the number of transformations and the number of terms kept. It approaches 64, 256 and 11,664 and never reaches them.

   ![Gain per kept term at the worst starting values](figures/gain_per_term.png)

5. **Twenty-five known formulas fit the picture.** Rows 12–36 of Milla and Chen's Table 1 follow one of three patterns: the gain increases with every transformation, drops once and then increases (the alternating quadratic series), or decreases to 2800 without reaching it (the alternating cubic series). Row 30 (z = 1/2) lies outside the region of the floor above and is handled separately.

   ![The 25 formulas against the bounds](figures/formulas.png)

6. **Checked twice.** The author's `verify.py` reproduces its recorded output exactly, and separate review scripts in `scripts/` rebuild every constant, enclosure and all 71 sign checks independently.

## The idea in plain words

Many formulas for 1/π are sums whose terms shrink geometrically. A classical identity rewrites such a sum with a much smaller argument, so each term then carries two times (quadratic) or three times (cubic) as many correct digits. A fair question: if you transform once and keep only **half (or a third) as many terms**, how much smaller is the error?

The answer is a number per kept term, called the gain. Transforming more often, or keeping more terms, always makes it larger. It rises toward 64, 11,664 and 256 for the three transformations and never reaches them. The smallest gain over all admissible starting values is about 23.66, 1976.3 and 88.47, and in all three cases the worst starting point is the same pair x = 1/9, a/b = 5/18.

## What was found

- **Monotone gains (Theorem 1).** On an explicit invariant region of starting values, the gain per kept term strictly increases with both the number of transformations and the number of terms kept, for signatures 2, 3 and 4. Its supremum is 64, 11,664 and 256.
- **One common worst case, and why (Theorem 2).** For each x the first gain has a unique best weight ω_r(x), these weights increase with x, and 3x < ω₃ < 5x < ω₄ < √(5x(1+x)) < ω₂. If x is capped at X, the minimizer is (X, min{ω_r(X), W(X)}). Each ω_r meets W once, at τ₂ ≈ 0.0154, τ₄ ≈ 0.0230 and τ₃ ≈ 0.0773, so the three minimizers coincide exactly when X ≥ τ₃. At X = 1/9 the common pair is x = 1/9, a/b = 5/18, with the original series cut to one term. The minimum values lie in 23.656616493089645–646, 1976.307604772334477–478 and 88.472385948642275–276. The proof reduces to 71 exact polynomial sign checks (§4).
- **Where the first two gains swap (Theorem 7).** For small x the two quadratic cases have their own transition curves, a/b = x(53/128 − 3209x/131072 + …) and a/b = x(15/64 − 915x/32768 + …). In the cubic case the second gain always wins, even with zero constant term.
- **Alternating series (Theorem 9).** In the quadratic cases the gain drops once and then increases; in the cubic case it decreases with every transformation to an infimum of 2800 that is never attained.
- **Twenty-five known formulas (Corollary 10).** Rows 12–36 of Milla and Chen's Table 1 all fall under these results; the table in §7 says which pattern each row follows.
- **Concrete enclosures (§8).** For Ramanujan's 1103 + 26390n series the first gain lies between 104.999999457193579 and 104.999999457193580, so 100ᴺ is always a valid improvement factor and 105ᴺ is not. Six transformations and two terms give π with error 2.31649 × 10⁻¹³²³; seven transformations and one term give 2.20618 × 10⁻¹³²⁵. These are accuracy figures in exact arithmetic, not timings.

## Review notes

Every numbered statement was checked independently with high-precision scripts (below): the setup and Lemmas 3–4, Theorem 1 and Lemma 5 on a grid in all three signatures; for Theorem 2, formula (20), the weights ω_r, the ordering (7), the cutoffs τ_r and every enclosure of §4.6, a grid search for (8) at five cutoffs, and all 71 sign certificates of §4.5 rebuilt in exact rational arithmetic (every row's degree matches the note's table); the three constants of Theorem 2, the boundary expansions of Theorem 7, Lemma 8 and Theorem 9, all twenty-five formulas (each sums to 1/π and follows the stated pattern), and the §8 enclosures. No mathematical errors were found. The author's own computational supplement (`verify.py` and the modules it calls, `series.csv`, `requirements.txt`, the expected output `checks.txt`) sits at the top level of this repository; `scripts/` holds the independent review checks. See [CHANGES.md](CHANGES.md) for what changed from the earlier staged version and what is still open.

## Files

| Path | Contents |
|---|---|
| `ramanujan-transforms.pdf` / `.tex` | the note |
| `verify.py`, `lemma_checks.py`, `extremum.py`, `cutoffs.py`, `boundary.py`, `intervals.py`, `numerical.py` | the author's computational supplement; `python3 verify.py` runs all of it (see `reviewer-notes.md`) |
| `series.csv`, `checks.txt`, `requirements.txt` | the regenerated table of §7, the expected output, pinned versions |
| `ramanujan-transforms-v3.tex`, `weights.pdf`, `plot.py`, `compare.py`, `reviewer-notes.md` | the author's own source, figure and notes |
| `figures/` | Figure 1 of the note (`fig1_weights.png`, `make_weights_figure.py`); the gain plot (`gain_per_term.png`, `make_figures.py`); `gain_map.png`, `formulas.png` and `pi_digits.png` (`make_more_figures.py`, which also asserts the floor and the table bounds it draws); page-1 preview |
| `scripts/d1_numeric.py` | Theorem 2: formula (20) against the series, ω_r as the root of (22), (7), monotonicity, τ_r and all §4.6 enclosures |
| `scripts/d2_certificate.py` | the 71 exact sign certificates of §4.5, row by row with degrees |
| `scripts/d3_region.py` | (8) by grid search at five cutoffs, and the bound 1 < H < 1/l² used in §4.4 |
| `scripts/c*.py` | checks written for the previous version; their equation numbers are the old ones (add 2 for (7)–(17), and old (19) is now (23)); the 27-sign certificate in `c3_theorem2.py` belongs to the old proof of Theorem 2 |
| `scripts/common5.py` | the three series, one transformation step, partial sums, errors and gains |
| `scripts/c1_basics.py` | A₁, h₁/h₀, Lemma 3, Lemma 4, preservation of S, (9)–(12) |
| `scripts/c2_region.py` | Theorem 1 and Lemma 5 on a grid: invariance, (7), (13)–(17), monotonicity |
| `scripts/c3_theorem2.py` | the three minima, a dense grid search, and the 27 exact sign certificates of §4 |
| `scripts/c3b_identity.py` | the identity (18) and the bounds on H |
| `scripts/c4_thm7.py` | Theorem 7: γ_r, the u/v coefficient table, D₀ and both curves |
| `scripts/c5_table.py` | the twenty-five formulas of §7 and the patterns of Corollary 10 |
| `scripts/c6_alt_and_sec8.py` | Theorem 9, Lemma 8, rows 30 and 33, the §8 normalization |
| `scripts/c7_limits.py` | the limits in (6) and Corollary 6 |
| `scripts/out/` | outputs |

Run with `python3 -I scripts/<name>.py` from inside `scripts/` (needs `mpmath` and `sympy`; the figures need `matplotlib`). `d2_certificate.py` takes a few minutes.

## Cite

See [CITATION.cff](CITATION.cff). DOI: to be added on release.

## License

CC BY 4.0.
