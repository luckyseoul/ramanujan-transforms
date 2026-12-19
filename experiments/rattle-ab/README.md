# Recovery A/B: C++ and Rattle

This folder times the [recovery method](../pi-recovery/pi_recovery.md) built two ways: with g++ from C++, and with [Rattle](https://github.com/anthropics/rattle), Anthropic's research-preview language, from a Rust-dialect source file. Both programs run the same steps on the same digits and save the recovered state. The script checks that the two states are byte for byte equal and that `pi_recover --check-state` verifies each one.

| File | What it is |
|---|---|
| [`ab_cpp.cpp`](ab_cpp.cpp) | C++ side. `recover()` and `split()` are those of `../pi-recovery/pi_recover.cpp`. |
| [`rattle/src/main.rs`](rattle/src/main.rs) | Rattle side: the same steps, in Rattle's Rust dialect. It is also plain Rust. |
| [`rattle/BUILD.bazel`](rattle/BUILD.bazel) | The Bazel rule that builds it inside a Rattle checkout. |
| [`build_rattle.sh`](build_rattle.sh) | Builds the Rattle compiler from source at a pinned commit. |
| [`run_ab.sh`](run_ab.sh) | Builds every side, makes the digits, runs the A/B and writes a results file. |

## What it measures

Each timed run parses the decimal digits, recovers the state and extends it by 10%. That is the "recover then extend" path of `pi_recover`, without the final square root and division. The tables report the median of nine runs after one warm-up, on one thread, and the peak resident memory.

The big-integer work in both programs is GMP's. Rattle's standard library has no big integers, so the Rattle program declares GMP's functions and calls them. That leaves the compilers only the glue between GMP calls, so the times should be close.

Rattle verifies programs, but not this one. A Rattle program that calls foreign code is built with `proved = False`, so no theorem covers this executable.

## Steps

You will need x86-64 Linux with AVX2, g++, GMP with its C++ bindings (`libgmp-dev`), GNU time (`time`), rustup, and [Bazelisk](https://bazel.build/install/bazelisk) installed as `bazel`. Building Rattle takes 4 to 6 hours on 12 cores with 32 GiB of memory, according to its README.

```sh
cd experiments/rattle-ab
./build_rattle.sh            # once; the compiler lands in ~/rattle/rattle/build/rattle
./run_ab.sh                  # RATTLE_DIR, REPEATS and SIZES change the defaults
```

`run_ab.sh` copies `rattle/` into the checkout as `//ab_pi` and builds it with `bazel build //ab_pi:pi_recover_ab`. Without a Rattle compiler it runs the other columns. If `rustc` is present, it also builds `main.rs` with rustc, to separate the compiler from the language.

## Status

The C++ side and the rustc build of `main.rs` have been run on a 4-core cloud VM. They gave byte-identical states at 10,000 and 100,000 places, and `pi_recover --check-state` verified each one. The Rattle build has not been run yet, so its Bazel rule and the dialect's handling of `main.rs` are untested.
