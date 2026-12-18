# Recovering a Chudnovsky partial sum from decimal digits of π

A trusted decimal prefix and a calculation of the final part of the corresponding series determine an **exact, reusable rational state**. The construction chooses its own series cutoff. It does not identify the original program's precision, memory layout or checkpoint files. This experiment follows the [v7 preprint](https://doi.org/10.5281/zenodo.25397672) and is separate from that release.

## Why recovery is possible

Use the [Chudnovsky series](https://www.craig-wood.com/nick/articles/pi-chudnovsky/) with $A=13591409$, $B=545140134$, $C=640320^3$ and $K=426880\sqrt{10005}$. Write

$$
M_k=\binom{6k}{3k}\binom{3k}{k}\binom{2k}{k},
\qquad S_j=\sum_{k=0}^j(-1)^k M_k\frac{A+Bk}{C^k},
\qquad S_\infty=\frac{K}{\pi}.
$$

Choose $m<N-1$. Since the $M_k$ are integers, $U=C^m S_m$ is an integer. Compute $M_m$ directly using the three binomial coefficients. Sum only the terms from $m+1$ through $N-1$ using binary splitting, obtaining $R=C^m(S_{N-1}-S_m)$. If $a/10^d$ approximates π to within $10^{-d}$, form

$$
W=C^m K\frac{10^d}{a}-R.
$$

**Recovery criterion.** For $a/10^d\ge3$, round $W$ to the nearest integer to recover $U$ whenever

$$
5\cdot10^6 C^m 10^{-d}+C^m(A+BN)(1728/C)^N<1/2.
$$

Indeed, the first term bounds the effect of replacing π by its decimal prefix, since $K/9<5\cdot10^6$. The ratio $M_{k+1}/M_k=24(6k+1)(2k+1)(6k+5)/(k+1)^3$ is below 1728. The series terms decrease in magnitude because even $(1+B/A)1728/C<1$. The first omitted term therefore bounds the remaining error by the second term. The criterion follows by adding both bounds. The program uses integer square roots, directed integer division, and an explicit allowance for each rounding operation.

For the first $m+1$ terms the restart triple is $(M_m,C^m,U)$. For adjacent triples $l,r$ the merge is

$$
(P_l P_r,\ Q_l Q_r,\ T_l Q_r+P_l T_r).
$$

Merge the recovered triple with the already computed suffix. Store $N$ and the resulting triple. The two ratios $P/Q=M_{N-1}/C^{N-1}$ and $T/Q=S_{N-1}$ determine everything needed to append a block starting at $N$. Common factors in the three integers have no effect.

## What 314 trillion places would require

For $d=314000000000000$, take $m=18026095263500$ and $N=22141292175351$. The two errors in the criterion are respectively below $10^{-19}$ and $10^{-33}$. This follows from $d-m\log_{10}C>26.12$ and $N\log_{10}(C/1728)-d>29.98$.

This choice sums **4,115,196,911,850 terms** to reconstruct the old state, or **18.5861%** of the original term count. It also requires the binomial seed, high-precision arithmetic, and access to the digits. Storing $C^m$ alone as a dense binary integer takes about 130.4 TB. The working set is several times larger: $U$ is about the same size as $C^m$, $M_m<1728^m$ takes up to about 24.2 TB, and the full-precision square root and division need room for their own operands and intermediate products. The [published digit archive](https://www.storagereview.com/review/after-the-pi-record-serving-a-130-tb-dataset-with-backblaze-b2) would need decoding. This is a size estimate. No record-scale run was performed.

## What the prototype verified

The input was a decimal string generated independently by the interval version of the Ramanujan iteration. For each test the recovered ratios matched a full binary split by integer cross multiplication. A separate higher-precision Gauss–Legendre calculation agreed with every extended decimal digit. The million-place state also survived export, reload and extension, with both resulting ratios verified exactly.

| Decimal places | Terms summed for recovery | Direct to target | Recovery plus extension |
|---|---:|---:|---:|
| 10,000 → 11,000 | 133 of 707 | 0.748 ms | 0.768 ms |
| 100,000 → 110,000 | 1,312 of 7,053 | 20.29 ms | 19.21 ms |
| 1,000,000 → 1,100,000 | 13,108 of 70,516 | 397.36 ms | 317.31 ms |

Single-thread medians of nine runs with GMP 6.3.0 on an AMD EPYC 9V74 virtual CPU. Input text was in memory. Timing includes decimal parsing for recovery, binary splitting, square roots and final division. It excludes disk transfer, decimal output and validation. No inference about record-scale runtime or priority is intended.

## Reproduction

Run from the repository root with a C++17 compiler, a 64-bit unsigned long, GMP and its C++ bindings. The commands build in a fresh temporary directory. The [input generator](pi_comparison.cpp) uses interval arithmetic and a Ramanujan iteration. The [recovery program](pi_recover.cpp) receives only the resulting decimal string.

~~~sh
set -e
src="$PWD/experiments/pi-recovery"
build=$(mktemp -d)
g++ -O3 -std=c++17 "$src/pi_comparison.cpp" -lgmpxx -lgmp -o "$build/pi_comparison"
g++ -O3 -std=c++17 "$src/pi_recover.cpp" -lgmpxx -lgmp -o "$build/pi_recover"
for d in 10000 100000 1000000; do
    "$build/pi_comparison" --digits "$d" > "$build/pi-$d.txt"
    "$build/pi_recover" "$build/pi-$d.txt"
    "$build/pi_recover" "$build/pi-$d.txt" --save "$build/state-$d.bin"
    "$build/pi_recover" --check-state "$build/state-$d.bin"
done
echo "Results in $build"
~~~

The benchmark compares the recovered state with a fresh binary split and checks the extended digits using Gauss–Legendre. The export command writes four GMP raw integers in order $N,P,Q,T$ and refuses to overwrite an existing file. It assumes the supplied digits are trustworthy. The separate state check reloads those integers, appends the additional terms and verifies both exact ratios at both lengths.

The fixed test sizes keep the machine-word products in range. A record-scale implementation would require different arithmetic, external storage and its own verification.
