# Changes

## v7.1 (20 December 2026)

- **Addendum.** New Section 9 summarizes the recovery method below as a potential way to resume a Chudnovsky calculation of π from a trusted decimal prefix: Proposition 11 (the rounding criterion, with proof), the 314-trillion-place term counts and storage estimates, and the prototype benchmark. The abstract, computational materials, AI statement and references (new [10], Chudnovsky and Chudnovsky 1988) mention it. Sections 1–8 are unchanged.
- **Links.** README, CITATION.cff and the recovery note now point to the v7.1 DOI.

- Added a [standalone experiment](experiments/pi-recovery/pi_recovery.md) on recovering a Chudnovsky calculation from trusted decimal digits of π. It includes the rounding proof, a certified input generator, C++ benchmarks, and checks of the exported state before and after extension. The archived paper and its verification suite are unchanged.

## v7 (18 December 2026)

- **Release.** Draft-preprint marks removed from the paper, companion note, README and citation file; DOI added.

- **Theorems 1 and 2.** Extend the positive region from x ≤ 1/9 to x ≤ (2 − √2)/4, equivalently z ≤ 1/2, with the same weight bounds. Section 3 proves the original range. Section 4.7 handles the first comparison on the added interval and proves that one step returns to the original range.
- **Sharp minima.** The common minimizing pair is now ((2 − √2)/4, (2 + 3√2)/24). The three minima are approximately 23.1621944579, 1785.5023671035 and 85.1242203098 in signature order 2, 3, 4. Section 8 retains the sharper enclosures at x ≤ 1/9.
- **Row 30.** All eleven positive rows now use the rational tests in §7. Only the first comparison for row 30 falls below the former cubic minimum. The classification and numerical entries of `series.csv` are unchanged. The [companion note](notes/row30_extension.pdf) uses v6 numbering.
- **Presentation.** README credit section moved back near the top. The row 30 companion note now carries the author line and house layout.
- **Verification.** Added `row30_check.py` to `verify.py` and checked the printed Theorem 2 intervals against the computed values. Extended the 71 sign tests to s endpoints 0.040, 0.018 and 0.021. The independent computation in `scripts/d2_certificate.py` reproduces every sign and all 18 maximum degrees. Updated the numerical checks, recorded outputs, figures and PDF.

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

All new and changed statements were reproduced independently (`scripts/d1_numeric.py`, `d2_certificate.py`, `d3_region.py`). No mathematical errors were found. One missing pointer: §4.4 stated 1 < H < 1/l² without a reason. It follows from Lemma 3 applied to the transformed series, since H = H₁⁺, z₊ = 4u(1−u) = Z and 1 − Z = l². That sentence is now in §4.4 of both the author's source and the house-layout copy (18 December 2026); `verify.py` still reproduces `checks.txt` exactly after the edit.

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

- The author's supplement (`verify.py` and its modules, `series.csv`, `requirements.txt`, `checks.txt`) is now in the repository. `python3 verify.py` (sympy 1.14.0, mpmath 1.3.0) reproduces `checks.txt` byte for byte, and agrees with the independent review on every number it shares (71 signs, the row degrees, τ_r, the three constants, the §8 enclosures).
- The author's `reviewer-notes.md` covers the source checks for Berndt–Bhargava–Garvan Theorem 9.4, Chan–Cooper Tables 4–6 and the DLMF numbers, and proposed the §4.4 sentence that is now in the text. DLMF 15.8.21 and 15.8.33 have since been checked and match; the Berndt–Bhargava–Garvan Theorem 9.4 and Chan–Cooper table numbering are still unchecked by the review, though the identity and all 25 input pairs reproduce numerically.
- The row-12 constants in the arXiv version of Milla–Chen are garbled; the review used the classical series 3 + 20n at z = −1/4.
