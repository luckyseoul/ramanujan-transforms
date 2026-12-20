# Machine-checked recovery criterion at 314 trillion places

[`pi_recovery.md`](../pi-recovery/pi_recovery.md) states that the recovery criterion holds at $d=314000000000000$, $m=18026095263500$ and $N=22141292175351$, with its two error terms below $10^{-19}$ and $10^{-33}$. These files prove that in AnTT, the proof checker in Anthropic's [Rattle](https://github.com/anthropics/rattle) release.

| Theorem | Statement |
|---|---|
| `Final.first-term` | $5\cdot10^6\,C^m\,10^{19} < 10^d$, so the first error term is below $10^{-19}$. |
| `Final.second-term` | $C^m(A+BN)\,1728^N\,10^{33} < C^N$, so the second is below $10^{-33}$. |
| `Final.criterion` | $2\,(5\cdot10^6\,C^m C^N + C^m(A+BN)\,1728^N\,10^d) < C^N 10^d$: the criterion, multiplied by $2C^N10^d$. |
| `Rounding.rounding` | If $\lvert E-4096\,U\rvert<5$ then $\lfloor (E+2048)/4096\rfloor = U$: the last step of `recover()`. |

Here $C=640320^3$, $A=13591409$ and $B=545140134$. In the files, `Cb`, `Kb` and `Ten` stand for $C$, $1728$ and $10$. They are sealed definitions, so a power such as $C^m$ stays a symbol and is never computed.

## How the proof works

`Bounds.antt` proves once that two bounds $x^k\le M\cdot10^e$ and $x^j\le N\cdot10^f$ give $x^{k+j}\le M'\cdot10^{e+f+s}$ whenever $MN\le M'\cdot10^s$, and the same for lower bounds. `Chain.antt` applies that 194 times, by repeated squaring, to bound $C^m$ and $1728^N$ from above and $C^{N-m}$ from below. Each mantissa keeps 50 digits, rounded up or down as the bound needs. Each step's side condition compares numerals of about 100 digits, which the kernel computes exactly. `Final.antt` combines the three bounds. [`gen_chain.py`](gen_chain.py) writes `Chain.antt`.

The margins are $10^{0.42}$ for the first bound and $10^{1.02}$ for the second. Changing one exponent by one in `Final.antt`, or lowering one mantissa by one in `Chain.antt`, makes the check fail.

## Checking

```sh
./check.sh            # clones Rattle to ~/rattle if needed and builds AnTT, about 15 minutes
```

It checks all files from source, with no cache, then rechecks the five theorems with AnTT's slow kernel, the one verified with Aeneas. [`check-log.txt`](check-log.txt) has that output from a 4-core cloud VM: 213 declarations admitted, every theorem passed, and no axioms.

## What is trusted

- The checker: AnTT's slow kernel, and its loader of the checked terms.
- The `nat` extension, which computes products and comparisons of numerals with the `num-bigint` crate. The theorems take 500 such answers at most.
- The statements: that `Final.criterion` is the criterion of `pi_recovery.md`. It is the inequality above, which a reader can compare with the printed statement in the log.

Not covered: the analysis behind the criterion, that the Chudnovsky series converges to $K/\pi$ with the stated tail bound, and the floor-error budget of `recover()`. Those are hypotheses of the criterion, as in `pi_recovery.md`.
