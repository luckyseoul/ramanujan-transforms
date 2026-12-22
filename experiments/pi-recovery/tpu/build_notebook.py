"""Write pi_recovery_tpu.ipynb with the module sources embedded, so the
notebook runs in Colab on its own. Run from this folder:
    python build_notebook.py
"""
import json
from pathlib import Path

here = Path(__file__).resolve().parent
RAW = "https://raw.githubusercontent.com/luckyseoul/ramanujan-transforms/main/experiments/pi-recovery"


def md(text):
    return {"cell_type": "markdown", "metadata": {}, "source": text.strip("\n").splitlines(True)}


def code(text):
    return {"cell_type": "code", "metadata": {}, "execution_count": None,
            "outputs": [], "source": text.strip("\n").splitlines(True)}


def writefile(name):
    return code(f"%%writefile {name}\n" + (here / name).read_text())


cells = [
    md("""
# Pi recovery on a TPU (JAX)

Port of `experiments/pi-recovery/pi_recover.cpp`: rebuild the exact Chudnovsky
binary-splitting state (N, P, Q, T) from a trusted decimal prefix of π, then
extend it by 10%. Every large multiplication runs on the TPU through an exact
bf16/f32 MXU convolution (`tpu_bignum.py`). Additions, shifts, comparisons,
small products and the last correction step of each division or square root
run on the host in Python ints.

**Runtime → Change runtime type → TPU**, then *Run all*. The checks:

1. random products on the TPU against Python's exact products,
2. the recovered state against the C++ prototype's `--save` file (byte for byte),
3. a fresh binary split (integer cross products), before and after extension,
4. all extended digits against an independent Gauss–Legendre reference.

Timings are medians of a few warm runs; the first run includes XLA compilation.
The C++ prototype is timed on this machine's CPU in the same notebook.
"""),
    code("""
import jax, sys, platform, os
print(jax.__version__, jax.devices())
print(platform.processor() or platform.machine(), os.cpu_count(), "host CPUs")
jax.config.update("jax_compilation_cache_dir", "/tmp/jax_cache")
sys.set_int_max_str_digits(0)
"""),
    writefile("tpu_bignum.py"),
    writefile("pi_recover_tpu.py"),
    writefile("ref_digits.cpp"),
    md("## C++ prototype and reference data (host CPU)"),
    code(f"""
%%bash
set -e
(dpkg -s libgmp-dev >/dev/null 2>&1) || (apt-get -qq update && apt-get -qq install -y libgmp-dev >/dev/null)
mkdir -p cpp && cd cpp
wget -q -O pi_recover.cpp {RAW}/pi_recover.cpp
wget -q -O pi_comparison.cpp {RAW}/pi_comparison.cpp
g++ -O3 -std=c++17 pi_comparison.cpp -lgmpxx -lgmp -o pi_comparison
g++ -O3 -std=c++17 pi_recover.cpp -lgmpxx -lgmp -o pi_recover
g++ -O3 -std=c++17 ../ref_digits.cpp -lgmpxx -lgmp -o ref_digits
for d in 10000 100000 1000000; do
  ./pi_comparison --digits $d > pi-$d.txt
  rm -f state-$d.bin && ./pi_recover pi-$d.txt --save state-$d.bin
  ./ref_digits $((d + d / 10)) > ref-$((d + d / 10)).txt
done
ls -la
"""),
    code("""
%%bash
cd cpp
for d in 10000 100000 1000000; do ./pi_recover pi-$d.txt; done | tee cpp_timings.txt
"""),
    md("## Engine self-test on the TPU"),
    code("""
import random, time
from tpu_bignum import Engine, BigArith
eng = Engine(threshold_bits=1)          # force every product onto the device
random.seed(2026)
cases = [(8, 8), (2048, 2048), (70000, 3000), (400000, 390000), (3_300_000, 3_300_000)]
for ba, bb in cases:
    a, b = random.getrandbits(ba) | 1, -(random.getrandbits(bb) | 1)
    t = time.perf_counter(); ok = eng.mul(a, b) == a * b
    print(f"{ba:>9} x {bb:<9} bits exact={ok}  {time.perf_counter() - t:.3f} s (first call compiles)")
    assert ok
full = (1 << (8 * 256 * 512)) - 1         # all-255 limbs, worst case for carries
assert eng.mul(full, full) == full * full
pairs = [(random.getrandbits(300000), random.getrandbits(200000)) for _ in range(16)]
assert eng.mul_many(pairs) == [x * y for x, y in pairs]
print("engine self-test passed")
"""),
    code("""
# Warm timing of one large product on the device vs Python's own int multiply.
for bits in (1 << 17, 1 << 19, 1 << 21, 3_300_000):
    a, b = random.getrandbits(bits), random.getrandbits(bits)
    eng.mul(a, b)
    t = time.perf_counter(); r = eng.mul(a, b); dt = time.perf_counter() - t
    t = time.perf_counter(); r2 = a * b; dp = time.perf_counter() - t
    assert r == r2
    print(f"{bits:>9} bits: TPU {dt * 1e3:8.2f} ms   Python int {dp * 1e3:8.2f} ms")
"""),
    md("## Recovery on the TPU"),
    code("""
from pi_recover_tpu import run
reports = []
for d, reps in ((10000, 5), (100000, 5), (1000000, 3)):
    eng = Engine()                          # default threshold: 2**17 bits
    rep = run(f"cpp/pi-{d}.txt", reference=f"cpp/state-{d}.bin",
              digits_ref=f"cpp/ref-{d + d // 10}.txt", repeats=reps, engine=eng)
    rep["device_calls"] = eng.stats["device_calls"]
    rep["device_products"] = eng.stats["device_products"]
    rep["host_products"] = eng.stats["host_products"]
    reports.append(rep)
    print()
"""),
    code("""
import re
cpp = open("cpp/cpp_timings.txt").read()
fresh = [float(x) for x in re.findall(r"Fresh direct total ([0-9.]+) ms", cpp)]
recov = [float(x) for x in re.findall(r"Recover then extend total ([0-9.]+) ms", cpp)]
print(f"{'places':>9} | {'TPU direct':>11} | {'TPU recover+ext':>15} | {'C++ direct':>10} | {'C++ recover+ext':>15} | state = C++ | digits ok")
for r, f, c in zip(reports, fresh, recov):
    print(f"{r['digits']:>9} | {r['Fresh direct']:>8.1f} ms | {r['Recover then extend']:>12.1f} ms | "
          f"{f:>7.1f} ms | {c:>12.1f} ms | {r.get('matches_cpp_state')} | {r.get('matches_digit_reference')}")
"""),
]

nb = {"cells": cells,
      "metadata": {"accelerator": "TPU",
                   "colab": {"provenance": []},
                   "kernelspec": {"display_name": "Python 3", "name": "python3"},
                   "language_info": {"name": "python"}},
      "nbformat": 4, "nbformat_minor": 0}
(here / "pi_recovery_tpu.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
print("wrote pi_recovery_tpu.ipynb")
