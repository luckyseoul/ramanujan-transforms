# Changes

## v6 (18 December 2026), unpublished draft preprint

Same title as v5. Marked as an unpublished draft preprint in the header, title block and footer.

- **New abstract.**
- **Theorem 2 rewritten.** It now gives a unique minimizing weight ω_r(x) for each x ≤ 1/9, proves the ω_r increase and are ordered as in (7), gives the minimizer (8) for any cutoff X ≤ 1/9, and shows the three minimizers coincide exactly when X ≥ τ₃ ≈ 0.0773. The pair (1/9, 5/18) and the three enclosures are unchanged.
- **§4 rewritten** ("Why the three minima coincide"): formula (20), the turning-point ratio (21)–(22), Figure 1, the ordering and monotonicity proofs, and a 71-function sign certificate (replacing the 27-sign certificate), with the cutoff table of §4.6.
- **Citations.** New [6] L. Milla, Ramanujan J. 59 (2022) 729–744. Old [6]–[8] become [7]–[9]; Han–Chen is now described as studying the remainder of a Ramanujan-type series.
- **Equation numbers.** Old (7)–(17) become (9)–(19); old (19) becomes (23).
- **Smaller fixes.** Lemma 5's signature-2 polynomial now reads 5 + 11s + 6s² − s³ − s⁴ (v5 had −2s³), with the bound (33/32)²(5 + 1/32)/4; Theorem 7 adds x³(1+w)/(w+x) ≤ x² for uniformity in the cubic case; Theorem 9 gives Z₊ < X/10000; rows 12–17 give u < X²/16 < 1/4096 and z₊ < 1/1024.
- **Computational materials and AI statement** revised.

### Review of v6

All new and changed statements were reproduced independently (`scripts/d1_numeric.py`, `d2_certificate.py`, `d3_region.py`). No mathematical errors were found. One small gap in exposition: §4.4 states 1 < H < 1/l² without a reason. It holds because n·M_n/(M_1 B^(n−1)) < 1 for n ≥ 2 (at most 0.844, 0.833 and 0.820 in signatures 2, 3, 4), so H − 1 < Z + Z² + … = 1/l² − 1; a one-line remark would close it.

## v5 (18 December 2026)

Replaces the staged v4 note "Sharp truncation error bounds for quadratic transforms of Ramanujan-type series".

- **Scope.** Signatures 2 (quadratic) and 3 (cubic) are added to signature 4. The constant term may now be zero; in the cubic case the lower bound on a/b is 0.
- **New Lemma 4** on the ratios A_N and their limits in all three signatures.
- **Theorem 2** (was Theorem 5) now gives three minima, 23.6566…, 1976.3076… and 88.4723…, all at x = 1/9, a/b = 5/18, proved by an exact polynomial sign certificate (new §4).
- **Theorem 7** (§5) adds the signature-2 transition curve and the cubic no-transition result; the signature-4 curve is unchanged.
- **§6** replaces the earlier alternating-series theorem (with constant 67861521/67108864) by Lemma 8 and Theorem 9.
- **§7** grows from twelve to twenty-five formulas (Milla–Chen Table 1, rows 12–36), with the k-pattern table of Corollary 10.
- **§8** gives enclosures for one row in each signature (rows 35, 31, 23).
- Reference [7] adds DLMF 15.8.21 and 15.8.33. The statement on the use of AI is revised. Supplementary files `verify.py`, `extremum.py` and `series.csv` are cited.

## Review

All statements were reproduced independently (see `scripts/`). No mathematical errors were found.

## Open items for the author (as of v6)

- The author's supplement (`verify.py` and its modules, `series.csv`, `requirements.txt`, `checks.txt`) is now in the repository. Its recorded output in `checks.txt` agrees with the independent review on every number it shares (71 signs, the row degrees, τ_r, the three constants, the §8 enclosures); the review did not rerun it.
- The author's `reviewer-notes.md` covers the source checks for Berndt–Bhargava–Garvan Theorem 9.4, Chan–Cooper Tables 4–6 and the DLMF numbers, and proposes a sentence for the 1 < H < 1/l² gap in §4.4; the independent review has not repeated those source checks.
- The row-12 constants in the arXiv version of Milla–Chen are garbled; the review used the classical series 3 + 20n at z = −1/4.
