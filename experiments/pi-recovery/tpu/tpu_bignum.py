"""Exact big-integer arithmetic with the large multiplications on TPU (JAX).

Design
------
TPUs have no native bignum type and weak 64-bit integer support, but their
matrix units (MXU) multiply bfloat16 values and accumulate in float32. Every
integer 0..256 is exact in bfloat16, every product of two bytes is exact in
float32, and a float32 sum of integers stays exact while it is below 2**24.

So a big integer is stored as base-256 limbs (bytes), grouped in blocks of
K = 256 limbs. The product of two numbers is the convolution of their limb
vectors, computed blockwise:

* one operand's blocks are expanded into K x 2K Toeplitz matrices,
* a batched matmul (bf16 in, f32 out) gives every block-by-block product;
  each entry is at most 256 * 255**2 < 2**24, so the result is exact,
* the entries are split into 12-bit halves and overlap-added in int32
  accumulators (no overflow up to 16384 blocks = 32 Mbit per operand),
* a carry pass on the device (byte split, two local carry rounds and a
  carry-lookahead associative scan) returns normalized bytes.

This is schoolbook multiplication, O(n^2) limb products, laid out for the MXU.
It is exact on any JAX backend, so it can be tested on CPU.

Host / device split (stated plainly)
------------------------------------
* On the device: every multiplication whose smaller operand has at least
  `threshold_bits` bits, including the carry normalization.
* On the host (Python int): additions, subtractions, shifts, comparisons,
  small multiplications, the final correction steps of division and square
  root, and converting between Python ints and limb arrays (linear time).
Division, square root, decimal parsing and powers are built from these, so
their large multiplications run on the device too.
"""
from __future__ import annotations

import functools
import math
import time

import numpy as np
import jax
import jax.numpy as jnp
from jax import lax

K = 256                 # limbs per block; a limb is one byte (base 256)
MAX_BLOCKS = 16384      # int32 accumulator bound, see _kernel


def _bucket(n: int) -> int:
    """Round a block count up to 2**p or 3 * 2**(p-1), limiting recompiles."""
    if n <= 2:
        return max(n, 1)
    p = (n - 1).bit_length()
    three = 3 << (p - 2)
    return three if three >= n else 1 << p


def _toeplitz(v):
    """(..., k) -> (..., k, 2k) with T[r, c] = v[c - r] for 0 <= c - r < k."""
    k = v.shape[-1]
    lead = v.shape[:-1]
    w = jnp.concatenate([v, jnp.zeros(lead + (k + 1,), v.dtype)], axis=-1)
    t = jnp.tile(w, (1,) * len(lead) + (k,))[..., : 2 * k * k]
    return t.reshape(lead + (k, 2 * k))


def _skew_sum(h, g):
    """h: (b, R, g, k). Returns s (b, R + g - 1, k) with s[r] = sum_j h[r - j, j]."""
    b, R, _, k = h.shape
    x = jnp.transpose(h, (0, 2, 1, 3))                       # (b, g, R, k)
    x = jnp.pad(x, ((0, 0), (0, 0), (0, g), (0, 0)))         # rows of R + g
    x = x.reshape(b, g * (R + g), k)[:, : g * (R + g - 1)]
    x = x.reshape(b, g, R + g - 1, k)                        # row j shifted by j
    return x.sum(axis=1)


def _normalize(planes, L, batch):
    """planes: list of (int32 array (batch, L) of nonnegative values < 2**31,
    limb offset). Returns uint8 (batch, L + 8): the normalized base-256 sum."""
    n = L + 8
    s = jnp.zeros((batch, n), jnp.int32)
    for x, off in planes:
        for t in range(4):
            s = s.at[:, off + t: off + t + L].add((x >> (8 * t)) & 255)
    # s <= 8 * 255. Two local rounds bring every entry to <= 256.
    for _ in range(2):
        hi = s >> 8
        s = (s & 255) + jnp.pad(hi, ((0, 0), (1, 0)))[:, :n]
    # Remaining carries are 0 or 1: carry-lookahead with generate/propagate.
    gen = s >= 256
    prop = s == 255

    def combine(x, y):
        gx, px = x
        gy, py = y
        return gy | (py & gx), px & py

    carry, _ = lax.associative_scan(combine, (gen, prop), axis=1)
    carry_in = jnp.pad(carry, ((0, 0), (1, 0)))[:, :n].astype(jnp.int32)
    return ((s + carry_in) & 255).astype(jnp.uint8)


@functools.lru_cache(maxsize=None)
def _kernel(batch: int, na: int, nb: int, g: int):
    """Jitted exact product of (batch) pairs: na-block by nb-block numbers."""
    assert nb % g == 0 and na + nb <= 2 * MAX_BLOCKS
    steps = nb // g
    L = na + nb

    def f(a, b):
        A = a.reshape(batch, na, K).astype(jnp.bfloat16)
        Bs = b.reshape(batch, steps, g, K).astype(jnp.bfloat16)
        Bs = jnp.moveaxis(Bs, 1, 0)                          # (steps, batch, g, K)
        j0s = jnp.arange(steps, dtype=jnp.int32) * g

        def step(carry, xs):
            acc_lo, acc_hi = carry
            Bc, j0 = xs
            T = _toeplitz(Bc)                                 # (batch, g, K, 2K)
            P = jnp.einsum("bik,bgkl->bigl", A, T,
                           preferred_element_type=jnp.float32)
            P = P.astype(jnp.int32)                           # exact, < 2**24
            out = []
            for X in (P & 4095, P >> 12):
                first, second = X[..., :K], X[..., K:]        # blocks i+jj, i+jj+1
                H = (jnp.pad(first, ((0, 0), (0, 1), (0, 0), (0, 0)))
                     + jnp.pad(second, ((0, 0), (1, 0), (0, 0), (0, 0))))
                out.append(_skew_sum(H, g))                   # (batch, na+g, K)
            new = []
            for acc, loc in zip((acc_lo, acc_hi), out):
                cur = lax.dynamic_slice(acc, (0, j0, 0), (batch, na + g, K))
                new.append(lax.dynamic_update_slice(acc, cur + loc, (0, j0, 0)))
            return tuple(new), None

        zero = jnp.zeros((batch, L, K), jnp.int32)
        (lo, hi), _ = lax.scan(step, (zero, zero), (Bs, j0s))
        # Each limb position receives at most 2*nb contributions of < 2**12,
        # so lo, hi < 2**31 and hi * 16 < 2**31 while nb <= 16384.
        lo = lo.reshape(batch, L * K)
        hi = (hi << 4).reshape(batch, L * K)                  # hi * 2**12 = (hi*16) * 256
        return _normalize([(lo, 0), (hi, 1)], L * K, batch)

    return jax.jit(f)


class Engine:
    """Exact integer multiplication with large products on JAX devices.

    threshold_bits: products whose smaller operand is shorter stay in Python.
    mem_budget: bytes allowed for one float32 block-product tensor per call.
    split_devices: split very large single products across all local devices.
    """

    def __init__(self, threshold_bits=1 << 17, mem_budget=1 << 30,
                 max_batch=64, devices=None, split_devices=True):
        self.threshold_bits = threshold_bits
        self.mem_budget = mem_budget
        self.max_batch = max_batch
        self.devices = list(devices) if devices is not None else jax.local_devices()
        self.split_devices = split_devices and len(self.devices) > 1
        self.reset_stats()

    def reset_stats(self):
        self.stats = dict(device_products=0, host_products=0, device_calls=0,
                          device_seconds=0.0, shapes=set())

    def platform(self):
        return self.devices[0].platform

    def _choose_g(self, batch, na, nb):
        g = nb & -nb                                          # largest power of 2 dividing nb
        while g > 1 and batch * na * g * 2 * K * 4 > self.mem_budget:
            g //= 2
        return g

    def mul(self, a: int, b: int) -> int:
        return self.mul_many([(a, b)])[0]

    def square(self, a: int) -> int:
        return self.mul_many([(a, a)])[0]

    def mul_many(self, pairs):
        """Exact products of a list of (a, b) Python int pairs."""
        results = [0] * len(pairs)
        units = {}        # (na, nb, device or None) -> list of (index, sign, x, y, shift)
        ndev = len(self.devices)
        for idx, (a, b) in enumerate(pairs):
            sign = -1 if (a < 0) != (b < 0) else 1
            x, y = abs(a), abs(b)
            if x.bit_length() < y.bit_length():
                x, y = y, x
            if y.bit_length() < self.threshold_bits:
                results[idx] = a * b
                self.stats["host_products"] += 1
                continue
            self.stats["device_products"] += 1
            nbx = -(-((x.bit_length() + 7) // 8) // K)
            nby = -(-((y.bit_length() + 7) // 8) // K)
            pieces = [(y, 0)]
            if self.split_devices and nby >= 4 * ndev and len(pairs) < ndev:
                # One large product: cut y into ndev pieces, one per device.
                step_bits = -(-y.bit_length() // ndev)
                step_bits = -(-step_bits // (8 * K)) * 8 * K
                mask = (1 << step_bits) - 1
                pieces = [((y >> (i * step_bits)) & mask, i * step_bits)
                          for i in range(ndev)]
                pieces = [(p, s) for p, s in pieces if p]
            for pos, (piece, shift) in enumerate(pieces):
                nbp = -(-((piece.bit_length() + 7) // 8) // K)
                na, nb = _bucket(nbx), _bucket(nbp)
                if nb > na:
                    na, nb = nb, na
                    item = (idx, sign, piece, x, shift)
                else:
                    item = (idx, sign, x, piece, shift)
                if na > MAX_BLOCKS:
                    raise ValueError("operand above %d bits" % (MAX_BLOCKS * K * 8))
                dev = pos if len(pieces) > 1 else None        # pieces: one per device
                units.setdefault((na, nb, dev), []).append(item)

        launched = []
        dev_i = 0
        t0 = time.perf_counter()
        for (na, nb, pinned), items in units.items():
            for start in range(0, len(items), self.max_batch):
                chunk = items[start:start + self.max_batch]
                batch = 1 << (len(chunk) - 1).bit_length()
                a_np = np.zeros((batch, na * K), np.uint8)
                b_np = np.zeros((batch, nb * K), np.uint8)
                for r, (_, _, x, y, _) in enumerate(chunk):
                    a_np[r] = np.frombuffer(x.to_bytes(na * K, "little"), np.uint8)
                    b_np[r] = np.frombuffer(y.to_bytes(nb * K, "little"), np.uint8)
                g = self._choose_g(batch, na, nb)
                fn = _kernel(batch, na, nb, g)
                if pinned is None:
                    dev = self.devices[dev_i % ndev]
                    dev_i += 1
                else:
                    dev = self.devices[pinned]
                out = fn(jax.device_put(a_np, dev), jax.device_put(b_np, dev))
                launched.append((chunk, out))
                self.stats["device_calls"] += 1
                self.stats["shapes"].add((batch, na, nb, g))
        for chunk, out in launched:
            host = np.asarray(out)
            for r, (idx, sign, _, _, shift) in enumerate(chunk):
                v = int.from_bytes(host[r].tobytes(), "little")
                results[idx] += sign * (v << shift)
        self.stats["device_seconds"] += time.perf_counter() - t0
        return results


class BigArith:
    """Division, square root, powers, products and decimal parsing on Engine."""

    SMALL = 4096   # bits; below this Python's own algorithms are fast enough

    def __init__(self, engine: Engine):
        self.e = engine
        self.mul = engine.mul
        self.mul_many = engine.mul_many
        self.div_fixups = 0

    # -- reciprocal and division ------------------------------------------
    def inv(self, D: int, p: int) -> int:
        """R close to 2**(bitlen(D) + p) / D (relative error about 2**-(p-4))."""
        nD = D.bit_length()
        if p <= 2048:
            s = max(0, nD - (p + 64))
            return (1 << (nD - s + p)) // (D >> s)
        h = p // 2 + 32
        Rh = self.inv(D, h)
        gbits = 64
        s = max(0, nD - (p + gbits))
        Dp = D >> s
        R0 = Rh << (p - h)
        shift = nD + p - s
        E = (1 << shift) - self.mul(Dp, R0)                  # scaled residual
        # Correction R0*E >> shift needs only about p - h + 64 bits of E.
        t = max(0, abs(E).bit_length() - (p - h + 96))
        Es = E >> t if E >= 0 else -((-E) >> t)
        corr = self.mul(Rh, Es)
        corr_shift = shift - (p - h) - t
        corr = corr >> corr_shift if corr >= 0 else -((-corr) >> corr_shift)
        return R0 + corr

    def div(self, N: int, D: int) -> int:
        """floor(N / D) for N >= 0, D > 0, exact."""
        if D <= 0 or N < 0:
            raise ValueError("div expects N >= 0 and D > 0")
        nN, nD = N.bit_length(), D.bit_length()
        if nN < nD:
            return 0
        qbits = nN - nD + 1
        if min(qbits, nD) <= self.SMALL:
            return N // D
        p = qbits + 32
        R = self.inv(D, p)
        s = max(0, nN - (p + 64))
        q = self.mul(N >> s, R) >> (nD + p - s)
        r = N - self.mul(q, D)
        fix = 0
        while r < 0:
            q -= 1
            r += D
            fix += 1
            if fix > 64:
                raise ArithmeticError("division estimate far off")
        while r >= D:
            q += 1
            r -= D
            fix += 1
            if fix > 64:
                raise ArithmeticError("division estimate far off")
        self.div_fixups += fix
        return q

    def floor_div(self, N: int, D: int) -> int:
        """floor(N / D) for any N and D > 0."""
        if N >= 0:
            return self.div(N, D)
        q = self.div(-N, D)
        return -q if self.mul(q, D) == -N else -q - 1

    # -- square root ------------------------------------------------------
    def isqrt(self, n: int) -> int:
        """floor(sqrt(n)); CPython's math.isqrt recursion with exact division."""
        if n < 0:
            raise ValueError("isqrt of negative")
        if n.bit_length() <= 2 * self.SMALL:
            return math.isqrt(n)
        c = (n.bit_length() - 1) // 2
        a, d = 1, 0
        for s in reversed(range(c.bit_length())):
            e = d
            d = c >> s
            a = (a << (d - e - 1)) + self.div(n >> (2 * c - e - d + 1), a)
        return a - (self.mul(a, a) > n)

    # -- powers and products ----------------------------------------------
    def power(self, base: int, exp: int) -> int:
        result = 1
        for bit in bin(exp)[2:]:
            result = self.mul(result, result)
            if bit == "1":
                result = self.mul(result, base)
        return result

    def pow10(self, d: int) -> int:
        return self.power(5, d) << d

    def product(self, values):
        """Product tree; each level's products go to the engine together."""
        vals = [v for v in values]
        if not vals:
            return 1
        while len(vals) > 1:
            pairs = [(vals[i], vals[i + 1]) for i in range(0, len(vals) - 1, 2)]
            nxt = self.mul_many(pairs)
            if len(vals) % 2:
                nxt.append(vals[-1])
            vals = nxt
        return vals[0]

    def parse_decimal(self, s: str, chunk: int = 4096) -> int:
        """Decimal digit string -> int; combine levels hi * 10**h + lo."""
        n = len(s)
        if n <= chunk:
            return int(s)
        levels = 0
        while chunk << levels < n:
            levels += 1
        s = s.rjust(chunk << levels, "0")
        vals = [int(s[i:i + chunk]) for i in range(0, len(s), chunk)]
        p10 = 10 ** chunk
        for _ in range(levels):
            his, los = vals[0::2], vals[1::2]
            prods = self.mul_many([(h, p10) for h in his])
            vals = [p + l for p, l in zip(prods, los)]
            p10 = self.mul(p10, p10)
        return vals[0]
