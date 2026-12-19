#!/bin/bash
# Runs the recovery A/B: the C++ program and the Rattle build of the same steps, on the same digits.
# Each program recovers the Chudnovsky state from the digits, extends it by 10%, and reports the
# median time of REPEATS runs. The script checks that the saved states are byte for byte equal and
# that pi_recover --check-state verifies each one, and logs peak memory with GNU time.
#
# Usage: ./run_ab.sh
# Settings: RATTLE_DIR (default $HOME/rattle, as build_rattle.sh makes it), REPEATS (default 9),
# SIZES (default "10000 100000 1000000").
# Needs g++, GMP with its C++ bindings (libgmp-dev), and GNU time (/usr/bin/time) for memory.
# rustc, if present, builds the same .rs file as a third column.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
recovery="$here/../pi-recovery"
rattle_dir=${RATTLE_DIR:-$HOME/rattle}
repeats=${REPEATS:-9}
sizes=${SIZES:-10000 100000 1000000}
work=$(mktemp -d)
echo "Work folder: $work"

g++ -O3 -std=c++17 "$here/ab_cpp.cpp" -lgmpxx -lgmp -o "$work/ab_cpp"
g++ -O3 -std=c++17 "$recovery/pi_comparison.cpp" -lgmpxx -lgmp -o "$work/pi_comparison"
g++ -O3 -std=c++17 "$recovery/pi_recover.cpp" -lgmpxx -lgmp -o "$work/pi_recover"
names=("C++ g++ -O3")
programs=("$work/ab_cpp")

if [ -x "$rattle_dir/rattle/build/rattle" ]; then
  rm -rf -- "${rattle_dir:?}/rattle/ab_pi"
  mkdir -p "$rattle_dir/rattle/ab_pi"
  cp -r "$here/rattle/." "$rattle_dir/rattle/ab_pi/"
  (cd "$rattle_dir/rattle" && bazel build //ab_pi:pi_recover_ab)
  cp "$rattle_dir/rattle/bazel-bin/ab_pi/pi_recover_ab" "$work/ab_rattle"
  names+=("Rattle O3")
  programs+=("$work/ab_rattle")
else
  echo "No Rattle compiler at $rattle_dir/rattle/build/rattle. Run ./build_rattle.sh first."
  echo "Running the other columns only."
fi

if command -v rustc > /dev/null; then
  rustc --edition 2024 -C opt-level=3 "$here/rattle/src/main.rs" -l gmp -o "$work/ab_rustc"
  names+=("rustc -O3")
  programs+=("$work/ab_rustc")
fi

timer=()
if [ -x /usr/bin/time ]; then timer=(/usr/bin/time -f %M -o); fi

results="$here/results-$(hostname)-$(date +%Y%m%d-%H%M%S).txt"
{
  echo "Recovery A/B, $(date -u +%Y-%m-%dT%H:%M:%SZ), $(hostname)"
  echo "CPU: $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
  echo "GMP: $(printf '#include <gmp.h>\n' | g++ -E -dM - | awk '/__GNU_MP_VERSION/ { v[$2] = $3 } END { print v["__GNU_MP_VERSION"] "." v["__GNU_MP_VERSION_MINOR"] "." v["__GNU_MP_VERSION_PATCHLEVEL"] }')"
  echo "Median of $repeats runs after one warm-up, one thread. Memory is peak resident set."
  echo
  printf '%-10s %-14s %14s %12s %s\n' places program "median ms" "peak MiB" checks
} | tee "$results"

for d in $sizes; do
  "$work/pi_comparison" --digits "$d" > "$work/pi-$d.txt"
  for i in "${!programs[@]}"; do
    state="$work/state-$i-$d.bin"
    if [ ${#timer[@]} -gt 0 ]; then
      out=$("${timer[@]}" "$work/mem-$i-$d.txt" "${programs[$i]}" "$work/pi-$d.txt" "$state" "$repeats")
      mib=$(awk '{ printf "%.1f", $1 / 1024 }' "$work/mem-$i-$d.txt")
    else
      out=$("${programs[$i]}" "$work/pi-$d.txt" "$state" "$repeats")
      mib=n/a
    fi
    ms=$(sed -E 's/.*, ([0-9.]+) ms$/\1/' <<< "$out")
    checks="state verified"
    "$work/pi_recover" --check-state "$state" > /dev/null || checks="CHECK FAILED"
    if [ "$i" -gt 0 ]; then
      cmp -s "$work/state-0-$d.bin" "$state" && checks+=", equals C++" || checks+=", DIFFERS FROM C++"
    fi
    printf '%-10s %-14s %14s %12s %s\n' "$d" "${names[$i]}" "$ms" "$mib" "$checks" | tee -a "$results"
  done
done
echo "Results saved to $results"
