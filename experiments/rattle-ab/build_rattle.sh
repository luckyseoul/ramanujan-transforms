#!/bin/bash
# Builds Anthropic's Rattle compiler from source, at a pinned commit.
# Rattle's README: 4 to 6 hours on 12 cores, 32 GiB of memory, x86-64 Linux with AVX2,
# rustup, Bazelisk installed as `bazel`, gcc, network access.
# Usage: ./build_rattle.sh [RATTLE_DIR]   (default: $HOME/rattle)
set -euo pipefail
dir=${1:-$HOME/rattle}
commit=3237c1496bb7566637d2bacf51c67d8c984d4e56

for tool in git rustup bazel gcc; do
  command -v "$tool" > /dev/null || { echo "missing: $tool" >&2; exit 1; }
done
grep -q avx2 /proc/cpuinfo || { echo "this CPU lacks AVX2, which Rattle needs" >&2; exit 1; }
mem_gib=$(awk '/^MemTotal/ { print int($2 / 1048576) }' /proc/meminfo)
[ "$mem_gib" -ge 30 ] || echo "warning: ${mem_gib} GiB of memory; Rattle's README asks for 32 GiB" >&2

if [ ! -d "$dir/.git" ]; then
  git clone https://github.com/anthropics/rattle "$dir"
fi
git -C "$dir" fetch --depth 1 origin "$commit"
git -C "$dir" checkout --detach "$commit"

(cd "$dir/antt" && rustup target add x86_64-unknown-linux-musl)
cd "$dir/rattle"
time ./bootstrap.sh
echo "Compiler: $dir/rattle/build/rattle"
