#!/bin/bash
# Checks the proofs with AnTT, the proof checker in Anthropic's Rattle release.
# Usage: ./check.sh [RATTLE_DIR]   (default: $HOME/rattle; ../rattle-ab/build_rattle.sh clones it there)
# Builds AnTT if needed (about 15 minutes and 9 GiB per its README), checks everything from source,
# then rechecks the theorems with AnTT's slow kernel, the one verified with Aeneas.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dir=${1:-$HOME/rattle}
commit=3237c1496bb7566637d2bacf51c67d8c984d4e56
if [ ! -d "$dir/.git" ]; then
  git clone https://github.com/anthropics/rattle "$dir"
  git -C "$dir" fetch --depth 1 origin "$commit"
  git -C "$dir" checkout --detach "$commit"
fi
antt=$dir/antt/target/release
[ -x "$antt/antt" ] || (cd "$dir/antt" && cargo build --release -p antt -p antt-core)
work=$(mktemp -d)
cp "$here"/*.antt "$work/"
printf '{"name": "recovery", "src": ".", "mounts": {"std": "%s", "native": "%s"}, "native-extensions": ["nat"]}\n' \
  "$dir/antt/lib" "$dir/antt/lib/native" > "$work/antt-project.json"
cache=$(mktemp -d)
cd "$work"
ANTT_CACHE_DIR=$cache "$antt/antt" check . --no-cache 2>&1 | grep '^\./'
ANTT_CACHE_DIR=$cache "$antt/antt" check . > /dev/null 2>&1
"$antt/antt-core" --kernel proved --allow-native-ext nat \
  --show recovery.Final.criterion --show recovery.Final.first-term --show recovery.Final.second-term \
  --show recovery.Rounding.rounding --show recovery.Rounding.rounding-half "$cache" |
  grep -E '^"recovery\.|axioms:|^passed'
