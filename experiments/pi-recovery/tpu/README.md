# Pi recovery on a TPU (JAX, Colab)

A port of [`../pi_recover.cpp`](../pi_recover.cpp) that runs the large multiplications on a TPU. It rebuilds the same exact Chudnovsky state (N, P, Q, T) from a trusted decimal prefix of π, extends it by 10%, and checks every step. Section 9 of the [preprint](https://doi.org/10.5281/zenodo.25397671) describes the method.

[Open the notebook in Colab](https://colab.research.google.com/github/luckyseoul/ramanujan-transforms/blob/main/experiments/pi-recovery/tpu/pi_recovery_tpu.ipynb), choose **Runtime → Change runtime type → a TPU**, then **Run all**. The notebook is self-contained. It writes the two Python modules, fetches and builds the C++ prototype with GMP on the Colab host, generates the inputs and reference data, and compares the results.

## Files

| File | Purpose |
|---|---|
| `tpu_bignum.py` | Exact big-integer multiplication on JAX devices, plus division, square root, powers, product trees and decimal parsing built on it |
| `pi_recover_tpu.py` | The recovery, extension, verification and timing, following `pi_recover.cpp` step for step |
| `ref_digits.cpp` | Independent reference digits (Gauss–Legendre with GMP `mpf`) for the extension check |
| `build_notebook.py` | Regenerates `pi_recovery_tpu.ipynb` from the files above |
| `pi_recovery_tpu.ipynb` | The Colab notebook |

## How the arithmetic fits the TPU

TPUs have no bignum type and weak 64-bit integer support. Their matrix units multiply bfloat16 values and accumulate in float32. Every integer from 0 to 256 is exact in bfloat16, a product of two bytes is exact in float32, and a float32 sum of integers stays exact below 2^24.

A number is stored as base-256 limbs in blocks of 256. A product is the convolution of the two limb vectors. One operand's blocks become 256 × 512 Toeplitz matrices, and a batched bf16 matmul with float32 output gives every block-by-block product. Each entry is at most 256 · 255² < 2^24, so the result is exact. The entries are split into 12-bit halves and overlap-added in int32 accumulators, which cannot overflow below 16,384 blocks (32 Mbit) per operand. A carry pass on the device returns normalized bytes. It splits bytes, does two local carry rounds and then a carry-lookahead associative scan.

This is schoolbook multiplication, O(n²) limb products laid out for the matrix unit. It is exact on any JAX backend, so the same code was tested on CPU.

**On the TPU:** every multiplication whose smaller operand has at least 2^17 bits, including its carry normalization. Binary-splitting merges at each tree level are batched into one device call per shape.

**On the host, in Python ints:** additions, subtractions, shifts, comparisons, products below the threshold, the final correction step of each division and square root, and the linear conversion between Python ints and limb arrays. Division uses a Newton reciprocal and square root uses CPython's `math.isqrt` recursion with that exact division, so their large products also run on the TPU. At 10,000 places every product falls below the threshold, so that size runs almost entirely on the host.

## Results

The notebook ran on 22 Dec 2026 on a Colab TPU v5e-1 runtime (JAX 0.11.2, one TPU device, 24 host CPUs). The older v2-8 runtime is no longer offered. The C++ prototype ran single-threaded on the same Colab host with GMP from Ubuntu. Times are medians of warm runs (5 at 10k and 100k, 3 at 1M). They include parsing, binary splitting, square roots and the final division, as in the C++.

| Decimal places | TPU direct | TPU recover + extend | C++ direct | C++ recover + extend | State = C++ | All digits match |
|---|---:|---:|---:|---:|:---:|:---:|
| 10,000 → 11,000 | 6.8 ms | 9.9 ms | 0.8 ms | 0.8 ms | yes | yes |
| 100,000 → 110,000 | 116.5 ms | 160.5 ms | 20.3 ms | 19.3 ms | yes | yes |
| 1,000,000 → 1,100,000 | 5,443 ms | 6,790 ms | 401.1 ms | 321.5 ms | yes | yes |

At each size:

- the recovered (N, P, Q, T) is identical to the C++ prototype's `--save` file,
- both exact ratios agree with a fresh binary split, before and after extension,
- every extended digit matches the Gauss–Legendre reference, which also matches the interval-arithmetic input at 10k, 100k and 1M places.

The engine self-test multiplied random operands up to 3.3 million bits, all-255 worst cases and a batch of 16 pairs, all exactly. One warm 3.3-million-bit product took 230.7 ms on the TPU, against 466.7 ms for Python's own int multiply. At 1M places the first recovery took 138 s because XLA compiled about 30 kernel shapes. Later runs in the same session reuse the compiled kernels.

The same code also ran on a 4-core CPU in the build sandbox with JAX's CPU backend. It matched the C++ state and all digits at all three sizes.

## What the numbers show

This version is correct but slower than GMP. GMP is 6× to 21× faster here, and recovery itself is 0.80× of the direct method on the TPU at 1M places, while the C++ gets 1.25×. Two things cause it.

- **Schoolbook versus FFT.** GMP multiplies million-digit numbers with FFT methods in about O(n log n). The TPU kernel does all n² limb products. The 3.3-million-bit product above reaches only a few TFLOP/s, well below the v5e's bf16 peak.
- **Memory-bound bookkeeping.** For every block product, the kernel splits, pads, shifts and accumulates the float32 output tensor. That costs more time than the matmul.

## Limits

- Fixed sizes only (10,000, 100,000 and 1,000,000 places), the same as the C++ prototype.
- Operands are capped at 32 Mbit by the int32 accumulators.
- Only one TPU device is used on v5e-1. On multi-device runtimes the engine spreads batches across devices and splits a single large product across them. That path was tested only on CPU with four simulated devices (exact products, and the 10k recovery matching the C++ state), not on a multi-device TPU. It was added after the Colab run and does not change the single-device path.
- No record-scale claim is made. A record-scale run would need sub-quadratic multiplication, external storage and its own verification.

Possible next steps are a Karatsuba or Toom layer above the device kernel, and smaller limbs (6 or 7 bits) so the matmul can sum over more terms before the float32 limit. Both would reduce the bookkeeping per block product.
