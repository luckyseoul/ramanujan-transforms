# Review notes for the Ramanujan transforms manuscript

These checks use the combined v3 source. The individual Python files, CSV, TeX source, figure, requirements and expected output are unchanged from the v3 archive. The separate 16-page author draft was unavailable for comparison.

## Section 4.4

After the display defining the normalized tail, insert the following sentence. The label below is the one used in v3.

~~~tex
Applying Lemma~\ref{tails} at the transformed argument \(u\) gives
\(1<H=H_1^+<1/(1-Z)=1/l^2\), since \(Z=4u(1-u)\) and \(l=1-2u\).
~~~

This supplies the missing cross-reference. The transformed series has positive argument and nonnegative weight, so the strict bounds of Lemma 3 apply.

## Section 2

Each equation number matches the identity used in v3.

| Reference | Substitution or operation |
| --- | --- |
| [DLMF 16.12.2](https://dlmf.nist.gov/16.12.E2) | Use \(a=1/(2r)\), \(b=(1-1/r)/2\). Both lower parameters on the right are 1. |
| [DLMF 15.8.18](https://dlmf.nist.gov/15.8.E18) | Set \(a=1/r\), \(b=1-1/r\) and take the input to be \(x\). The new argument is \(4x(1-x)\). |
| [DLMF 15.8.21](https://dlmf.nist.gov/15.8.E21) | Take \(a=b=1/2\) and input \(s^2\) for positive \(s\). Rearrange and square to get \(J=(1+s)^2\). |
| [DLMF 15.8.33](https://dlmf.nist.gov/15.8.E33) | Use \(z=s\) and square to get \(J=(1+2s)^2\). |
| [Berndt, Bhargava and Garvan, Theorem 9.4, equation (9.5)](https://qseries.org/fgarvan/papers/alternativebases.pdf#page=54) | Set the authors’ \(x=s\) and square to get \(J=1+3s\) and \(u=s^2\). |

For negative \(s\), use the real-analytic continuation stated in Section 6. Direct substitution of \(\sqrt{s^2}=s\) in the principal-root formula only works for nonnegative \(s\).

## Section 7

[Chan and Cooper](https://doi.org/10.1017/S0305004112000254) use level 2 for the signature-four series. Their [Tables 4–6](https://www.researchgate.net/publication/232016510_Rational_analogues_of_Ramanujan%27s_series_for_1p) reproduce all 25 input pairs in the CSV after the conversion \(z=B x_{\rm CC}\), \(\eta=\lambda_{\rm CC}\). Exact rational comparisons gave the following matches, independent of row order.

| Table | Signature | B | CSV rows | Matches |
| --- | --- | --- | --- | --- |
| 4 | 4 | 256 | 12–23 | 12/12 |
| 5 | 3 | 108 | 24–32 | 9/9 |
| 6 | 2 | 64 | 33–36 | 4/4 |

These comparisons check the input data. The computed gains are results of the present manuscript.

## Reproduction

Save the following files together with the exact names shown. The verifier reads the TeX source as text. A TeX installation is unnecessary for verification.

- verify.py, lemma_checks.py, extremum.py, cutoffs.py, boundary.py, intervals.py, numerical.py
- series.csv, ramanujan-transforms-v3.tex, requirements.txt

~~~sh
python3 -m pip install -r requirements.txt
python3 verify.py
~~~

The output matched checks.txt, including 71 sign checks, 25 regenerated table rows and 375 numerical comparisons at 110 decimal digits. The code checks specified calculations. The infinite-index conclusions also require the analytic proofs.

For the optional figure and its independent checks, add plot.py and compare.py, install matplotlib 3.10.8 and run those two scripts in that order. The included weights.pdf is the prebuilt figure used by the TeX source.
