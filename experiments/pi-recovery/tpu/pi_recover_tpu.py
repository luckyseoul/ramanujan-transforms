"""Pi-recovery (Chudnovsky state from trusted decimal digits) on TPU with JAX.

A port of ../pi_recover.cpp. Same series, same cutoffs m and N, same
recovery criterion and rounding test, so the recovered state (N, P, Q, T)
is the same integers the C++ prototype saves with --save. The large
multiplications run on the JAX device through tpu_bignum.Engine; see that
module for exactly what stays on the host.

Usage (CPU or TPU):
    python pi_recover_tpu.py pi-10000.txt [--reference state-10000.bin]
                             [--digits-ref pi-11000.txt] [--repeats 3]
"""
from __future__ import annotations

import argparse
import statistics
import sys
import time

from tpu_bignum import BigArith, Engine

C = 640320 ** 3
A, B, G = 13591409, 545140134, 4096
Q1 = 10939058860032000            # C / 24
# digits -> (m, terms N, target terms after a 10% extension), as in the C++.
CASES = {10000: (573, 707, 778), 100000: (5740, 7053, 7759),
         1000000: (57407, 70516, 77567)}
LEAF = 32                         # terms per host-side leaf block


def check(ok, why):
    if not ok:
        raise RuntimeError(why)


def term(k):
    if k == 0:
        return 1, 1, A
    p = (6 * k - 5) * (2 * k - 1) * (6 * k - 1)
    t = p * (A + B * k)
    return p, Q1 * k ** 3, -t if k % 2 else t


def split_host(lo, hi):
    """Same recursion as split() in pi_recover.cpp, Python ints."""
    if hi == lo + 1:
        return term(lo)
    mid = (lo + hi) // 2
    lp, lq, lt = split_host(lo, mid)
    rp, rq, rt = split_host(mid, hi)
    return lp * rp, lq * rq, lt * rq + lp * rt


class PiRecovery:
    def __init__(self, engine: Engine):
        self.engine = engine
        self.ar = BigArith(engine)

    # Binary splitting, level by level so each level's products are batched.
    # The merged integers depend only on the range, not on the tree shape.
    def split(self, lo, hi):
        blocks = [split_host(a, min(a + LEAF, hi)) for a in range(lo, hi, LEAF)]
        while len(blocks) > 1:
            pairs = []
            for i in range(0, len(blocks) - 1, 2):
                (lp, lq, lt), (rp, rq, rt) = blocks[i], blocks[i + 1]
                pairs += [(lp, rp), (lq, rq), (lt, rq), (lp, rt)]
            prods = self.engine.mul_many(pairs)
            nxt = [(prods[j], prods[j + 1], prods[j + 2] + prods[j + 3])
                   for j in range(0, len(prods), 4)]
            if len(blocks) % 2:
                nxt.append(blocks[-1])
            blocks = nxt
        return blocks[0]

    def join(self, l, r):
        lp, lq, lt = l
        rp, rq, rt = r
        p, q, a, b = self.engine.mul_many([(lp, rp), (lq, rq), (lt, rq), (lp, rt)])
        return p, q, a + b

    def multinomial(self, m):
        """M_m = (6m)! / ((3m)! m!^3) = C(6m,3m) C(3m,m) C(2m,m), by primes."""
        n = 6 * m
        sieve = bytearray([1]) * (n + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, int(n ** 0.5) + 1):
            if sieve[i]:
                sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))

        def v(x, p):
            e = 0
            while x:
                x //= p
                e += x
            return e

        factors, cur = [], 1
        for p in range(2, n + 1):
            if sieve[p]:
                e = v(6 * m, p) - v(3 * m, p) - 3 * v(m, p)
                if e:
                    cur *= p ** e
                    if cur.bit_length() > 4096:
                        factors.append(cur)
                        cur = 1
        factors.append(cur)
        return self.ar.product(factors)

    def recover(self, digits_str, d):
        """digits_str: '3' followed by d decimals. Returns (P, Q, T)."""
        m, n, _ = CASES[d]
        ar, mul = self.ar, self.engine.mul
        a = ar.parse_decimal(digits_str)
        base = ar.pow10(d)
        z = ar.power(10005, 3 * m) << (18 * m)               # C = 2**18 * 10005**3
        check(3 * base <= a < 4 * base, "bad prefix")
        check(G * 5000000 * z < base, "insufficient known precision")
        s = G * 426880 * z
        y = ar.isqrt(10005 * self.engine.square(s))            # floor(G z K)
        v = ar.div(mul(y, base), a)
        M = self.multinomial(m)
        rp, rq, rt = self.split(m + 1, n)
        P, T = self.engine.mul_many([(M, rp), (M, rt)])
        check(G * P * (A + B * n) < (C // 1728) * rq, "insufficient suffix")
        estimate = v - ar.floor_div(G * T, rq)
        U = (estimate + G // 2) // G
        check(abs(estimate - G * U) < 5, "inconsistent digit prefix")
        zq, Uq = self.engine.mul_many([(z, rq), (U, rq)])
        return P, zq, Uq + T

    def check_ratios(self, state, terms):
        dp, dq, dt = self.split(0, terms)
        sp, sq, st = state
        x = self.engine.mul_many([(sp, dq), (dp, sq), (st, dq), (dt, sq)])
        check(sq > 0 and x[0] == x[1] and x[2] == x[3],
              "recovered rational state mismatch")

    def evaluate(self, state, d2):
        """floor(10**d2 * 426880 sqrt(10005) Q / T), working at about d2 digits
        plus guard bits (the C++ uses mpf at a similar precision)."""
        _, Q, T = state
        ar = self.ar
        W = int((d2 + 40) * 3.3219280948873626) + 64
        sq = ar.isqrt(10005 << (2 * W))                      # sqrt(10005) * 2**W
        sh = max(0, T.bit_length() - (W + 64))
        Qt, Tt = Q >> sh, T >> sh
        num = self.engine.mul(426880 * sq, Qt)
        num = self.engine.mul(num, ar.pow10(d2))
        return ar.div(num, Tt << W)


def read_digits(path):
    text = "".join(open(path).read().split())
    check(text.startswith("3.") and text[2:].isdigit(), "expected 3. then digits")
    return "3" + text[2:], len(text) - 2


def read_gmp_raw(path):
    """Four mpz_out_raw integers: 4-byte big-endian signed size, magnitude."""
    data = open(path, "rb").read()
    out, pos = [], 0
    while pos < len(data):
        size = int.from_bytes(data[pos:pos + 4], "big", signed=True)
        mag = int.from_bytes(data[pos + 4:pos + 4 + abs(size)], "big")
        out.append(-mag if size < 0 else mag)
        pos += 4 + abs(size)
    return out


def run(path, reference=None, digits_ref=None, repeats=3, engine=None, log=print):
    engine = engine or Engine()
    pr = PiRecovery(engine)
    digits, d = read_digits(path)
    check(d in CASES, "use 10000, 100000 or 1000000 decimal places")
    m, n, n2 = CASES[d]
    d2 = d + d // 10
    log(f"{d} -> {d2} places on {engine.platform()} ({len(engine.devices)} device(s)). "
        f"Recovery sums {n - 1 - m} of {n} terms, extension adds {n2 - n}.")
    report = {"digits": d, "platform": engine.platform()}

    t0 = time.perf_counter()
    state = pr.recover(digits, d)
    report["first_recover_s"] = time.perf_counter() - t0   # includes compiles
    pr.check_ratios(state, n)
    log("Exact state verified by integer cross products against a fresh split.")
    if reference:
        ref = read_gmp_raw(reference)
        check(ref == [n, *state], "state differs from the C++ --save file")
        log("State (N, P, Q, T) is identical to the C++ prototype's saved state.")
        report["matches_cpp_state"] = True
    ext = pr.join(state, pr.split(n, n2))
    pr.check_ratios(ext, n2)
    D = pr.evaluate(ext, d2)
    check(D // pr.ar.pow10(d2 - d) == pr.ar.parse_decimal(digits), "extension disagrees with input prefix")
    if digits_ref:
        rdig, rd = read_digits(digits_ref)
        check(rd == d2 and D == pr.ar.parse_decimal(rdig), "extended digits differ")
        log(f"All {d2} extended digits match the independent reference.")
        report["matches_digit_reference"] = True

    names = ["Fresh direct", "Recover then extend"]
    times = {k: [] for k in names}
    builds = []
    for i in range(repeats + 1):               # first round warms up
        for mode in ((0, 1) if i % 2 == 0 else (1, 0)):
            t = time.perf_counter()
            if mode == 0:
                st = pr.split(0, n2)
            else:
                st = pr.recover(digits, d)
                built = time.perf_counter() - t
                st = pr.join(st, pr.split(n, n2))
            val = pr.evaluate(st, d2)
            el = time.perf_counter() - t
            check(val == D, "timed run gave different digits")
            if i:
                times[names[mode]].append(el)
                if mode == 1:
                    builds.append(built)
    for k in names:
        report[k] = statistics.median(times[k]) * 1000
    report["recover_only_ms"] = statistics.median(builds) * 1000
    log(f"Fresh direct total {report['Fresh direct']:.1f} ms.")
    log(f"Recover then extend total {report['Recover then extend']:.1f} ms, "
        f"of which original-length state {report['recover_only_ms']:.1f} ms.")
    log(f"Median of {repeats} runs, direct / recovered "
        f"{report['Fresh direct'] / report['Recover then extend']:.3f}x. "
        f"First recovery incl. compilation {report['first_recover_s']:.1f} s.")
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("digits")
    ap.add_argument("--reference")
    ap.add_argument("--digits-ref")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--threshold-bits", type=int, default=1 << 17)
    args = ap.parse_args()
    sys.set_int_max_str_digits(0)
    rep = run(args.digits, args.reference, args.digits_ref, args.repeats,
              Engine(threshold_bits=args.threshold_bits))
    print(rep)
