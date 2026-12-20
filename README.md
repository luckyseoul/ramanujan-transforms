# Sharp truncation error bounds for quadratic and cubic transforms of Ramanujan-type series

Nicholas Perry ([ORCID 0009-0006-4412-4445](https://orcid.org/0009-0006-4412-4445)) · Independent researcher, Council Bluffs, Iowa · 20 December 2026

**Version 7.1** · [Paper](ramanujan-transforms.pdf) · [LaTeX source](ramanujan-transforms.tex) · [Formula table](series.csv) · [Changes](CHANGES.md)

Preprint, not peer reviewed. DOI [10.5281/zenodo.25439418](https://doi.org/10.5281/zenodo.25439418) (this version; [all versions](https://doi.org/10.5281/zenodo.25397671)).

**Row 30 now falls under Theorem 1.** The positive region extends through $z=1/2$, the largest positive argument in the table. All eleven positive formulas satisfy the same theorem. Section 4.7 proves the extra step needed for starts beyond $x=1/9$. Section 8 retains the sharper bounds for the smaller region.

## Credit

The series go back to Srinivasa Ramanujan (*Modular equations and approximations to π*, 1914). The quadratic and cubic transformations used here are those of Ramanujan's theories of elliptic functions to alternative bases, proved by Bruce Berndt, S. Bhargava and Frank Garvan (Trans. AMS, 1995). The cubic one is the counterpart of Jacobi's identity found by Jonathan and Peter Borwein (Trans. AMS, 1991). Jesús Guillera showed how iterations of this kind come from weighted hypergeometric identities (Integral Transforms Spec. Funct., 2016). Remainders of Ramanujan-type series were studied by Xue-Feng Han and Chao-Ping Chen (Expo. Math., 2022), by Lorenz Milla (Ramanujan J., 2022) and by Lorenz Milla and Chao-Ping Chen (J. Math. Anal. Appl., 2025), whose Table 1 supplies the twenty-five formulas of §7. The rational series of signature four are also in Heng Huat Chan and Shaun Cooper (Math. Proc. Cambridge Philos. Soc., 2012). This note merely completes the last elements of their work. It compares the error before and after one transformation when the number of terms is divided by the degree of the transformation, and finds the exact worst case for each of the three transformations.

## How much does one transformation buy?

Compare the absolute error in the reciprocal of a partial sum using $mN$ original terms with the error using $N$ terms after a transformation of degree $m$. The gain $G_{k,N}$ is the $N$th root of the ratio of these errors at levels $k$ and $k+1$. A gain of 100 means the error shrinks by a factor of $100^N$. The comparison uses exact arithmetic. Running time also depends on the cost of the transformation.

For Ramanujan's series with weight $1103+26390n$, a quadratic transformation followed by $N$ terms beats $2N$ original terms by a factor of at least $104.999999457^N$. The factor $105^N$ already fails at $N=1$. Six transformations and two terms give an absolute error between $2.31649$ and $2.31650$ times $10^{-1323}$ in the approximation to π.

![Accuracy of the 1103 series after successive transformations](figures/pi_digits.png)

## Sharp bounds for positive series

Write $z=4x(1-x)$ with $0<x<1/2$, and let $w=a/b$. Theorem 1 applies to $0<x\le X_*=(2-\sqrt{2})/4$ and $w\le W(x)=1/3-x/2$. The lower weight bound is $w\ge x$ for signatures 2 and 4 and $w\ge 0$ for signature 3. The upper cutoff on $x$ is equivalent to $z\le 1/2$. We make no claim that this cutoff is maximal.

For every admissible start the gain increases strictly in both the transformation count and the number of retained terms. The minimum occurs at $k=0$, $N=1$. The table gives approximate minima for two regions and the exact supremum, which is never attained. Theorem 2 and §8 enclose each minimum in an interval of width $10^{-15}$.

| Signature | Degree | Minimum through $x=1/9$ | Minimum through $z=1/2$ | Supremum |
|---|---|---:|---:|---:|
| 2 | Quadratic | 23.6566164931 | 23.1621944579 | 64 |
| 3 | Cubic | 1976.3076047723 | 1785.5023671035 | 11,664 |
| 4 | Quadratic | 88.4723859486 | 85.1242203098 | 256 |

![First gain relative to the minimum for each signature](figures/gain_map.png)

### Why all three minima coincide in location

Theorem 2 finds a unique minimizing weight $\omega_r(x)$ for each signature before applying the upper bound. These weights increase with $x$ and satisfy

$$
3x<\omega_3(x)<5x<\omega_4(x)<\sqrt{5x(1+x)}<\omega_2(x).
$$

For a cutoff $X$, the minimizing pair is $(X,\min\{\omega_r(X),W(X)\})$. The three curves meet the cap at about 0.01542, 0.02305 and 0.07732 for signatures 2, 4 and 3 respectively. From the last crossing onward, the cap forces all three minima to the same corner. The corner moves from $(1/9,5/18)$ at the original cutoff to $((2-\sqrt{2})/4,(2+3\sqrt{2})/24)$ at the new cutoff.

![The three minimizing weights and the common cap](figures/fig1_weights.png)

![Gain per retained term at the common worst starting point](figures/gain_per_term.png)

### What row 30 changes

Row 30 has $z=1/2$ and $w=1/(6\sqrt{2})$. It reaches the new argument cutoff, but its weight lies below the cap. Its first gain of **1829.1036698218** lies between the two cubic minima. It is the only comparison for this row below the old minimum. The neighboring gains are $G_{0,2}\approx 2997.75$ and $G_{1,1}\approx 2799.95$, and all later comparisons increase in each index.

The [two-page note](notes/row30_extension.pdf) ([source](notes/row30_extension.tex)) records the derivation against v6. The current proof is in §§3–4 of the [paper](ramanujan-transforms.pdf).

### Classification of all 25 formulas

For rows 12–36 in Milla and Chen's Table 1, the gain increases with $N$ at every level. For fixed $N$, Corollary 10 gives three patterns as the transformation count increases.

| Rows | Series | Behavior |
|---|---|---|
| 18–23, 30–32, 35–36 | 11 positive | Strict increase |
| 12–17, 33–34 | 8 alternating quadratic | One drop, then strict increase |
| 24–29 | 6 alternating cubic | Strict decrease, with overall infimum 2800 at the one-term limit |

Theorem 7 also locates the two transition curves for small weights in the quadratic cases. Theorem 9 treats the alternating cases.

![The 25 formulas compared with the bounds](figures/formulas.png)

## Resuming a π calculation from a decimal prefix

**Can a decimal prefix of π be used to resume a calculation?** The [recovery proof and benchmark](experiments/pi-recovery/pi_recovery.md) show how to reconstruct the two exact Chudnovsky ratios needed to append more terms. Version 7.1 summarizes the method in Section 9 of the paper as a potential way to resume a record calculation.

Starting with one million trusted decimal places, the [C++ prototype](experiments/pi-recovery/pi_recover.cpp) summed 13,108 of the original 70,516 terms and recovered both ratios exactly. Extending to 1.1 million places took 317 ms including recovery, versus 397 ms for a fresh calculation in one local benchmark. The [input generator](experiments/pi-recovery/pi_comparison.cpp) uses an independent Ramanujan iteration. The 314-trillion-place calculation in the note estimates term counts and storage only.

## Reproduce the checks

Run from the repository root with Python 3. The full verifier includes the extension and compares the regenerated table with [series.csv](series.csv).

```sh
python3 -m pip install -r requirements.txt
python3 verify.py
python3 verify.py | diff -u checks.txt -
```

Run `python3 row30_check.py` for the extension alone. It checks the rational inequalities in §4.7, certifies the new minima and row 30 comparisons by interval arithmetic, and tests all eleven positive rows against (5). The proof for arbitrary indices is in the paper.

The independent checks run from [scripts](scripts). The exact polynomial calculation takes several minutes.

```sh
cd scripts
python3 d1_numeric.py
python3 d2_certificate.py
python3 d3_region.py
```

| Files | Purpose |
|---|---|
| [verify.py](verify.py), [checks.txt](checks.txt) | Run the supplement and compare with the recorded output |
| [extremum.py](extremum.py), [cutoffs.py](cutoffs.py), [row30_check.py](row30_check.py) | Polynomial signs, crossings, enlarged region and endpoint estimates |
| [lemma_checks.py](lemma_checks.py), [boundary.py](boundary.py) | Lemmas 4–5 and the small-weight expansions |
| [intervals.py](intervals.py), [numerical.py](numerical.py) | Directed bounds, table regeneration and 375 numerical comparisons |
| [scripts/d1_numeric.py](scripts/d1_numeric.py) | Independent high-precision checks of weights, crossings and minima |
| [scripts/d2_certificate.py](scripts/d2_certificate.py) | Independent rational verification of 71 signs and 18 maximum degrees |
| [scripts/d3_region.py](scripts/d3_region.py) | Grid comparisons at six cutoffs and numerical checks on the normalized tail |
| [scripts/out](scripts/out) | Recorded review output |
| [figures](figures) | Figures and generation scripts. Regenerating the figures also requires Matplotlib. |
| [SHA256SUMS](SHA256SUMS) | Run `sha256sum -c SHA256SUMS` from the repository root to check file integrity |

The `scripts/c*.py` checks, `ramanujan-transforms-v3.tex`, `weights.pdf`, `plot.py`, `compare.py` and [reviewer-notes.md](reviewer-notes.md) preserve earlier work. Their equation numbers and cutoff values refer to the corresponding earlier drafts. The current paper and `d*.py` checks use the extended region.

## Citation and license

See [CITATION.cff](CITATION.cff). The manuscript and supplement are licensed under CC BY 4.0.
