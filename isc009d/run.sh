#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 verify_archive.py
PIN=0ba906cb14b1c241476134d7403a811b382ca498
BASE=5c9d87880f948e20105209070adfb3b0eda588c5
git cat-file -e "$BASE:isc009b/bench.c"
# Use exact historical harness bytes, not modified working-tree code.
cmp isc009b/bench.c <(git show "$BASE:isc009b/bench.c")
for f in avx2 avx512f avx512dq; do grep -qw "$f" /proc/cpuinfo || { echo "HOLD: missing $f"; exit 2; }; done
UPSTREAM=${MLKEM_NATIVE_DIR:-"$HOME/isc009d-mlkem-native"}
if [[ ! -d "$UPSTREAM/.git" ]]; then git clone https://github.com/pq-code-package/mlkem-native.git "$UPSTREAM"; fi
[[ -z "$(git -C "$UPSTREAM" status --porcelain)" ]]
git -C "$UPSTREAM" fetch origin tag v1.2.0
git -C "$UPSTREAM" checkout --detach "$PIN"
[[ "$(git -C "$UPSTREAM" rev-parse HEAD)" == "$PIN" ]]
[[ "$(git -C "$UPSTREAM" rev-parse 'v1.2.0^{commit}')" == "$PIN" ]]
OUT=isc009d/results
[[ ! -e "$OUT" ]] || { echo 'Refusing to overwrite results'; exit 1; }
mkdir "$OUT"
BUILD=$(mktemp -d)
GEN=isc009d/_base.generated.h
[[ ! -e "$GEN" ]]
trap 'rm -rf "$BUILD"; rm -f "$GEN"' EXIT
python3 - <<'PY'
from pathlib import Path
s=Path("isc009b/bench.c").read_bytes()
marker=b"static const char *names[]="
assert s.count(marker)==1
Path("isc009d/_base.generated.h").write_bytes(s.split(marker)[0])
PY
{ git rev-parse HEAD; git -C "$UPSTREAM" rev-parse HEAD; uname -a; lscpu; gcc --version; } > "$OUT/environment.txt"
FLAGS=(-O3 -march=native -DMLK_CONFIG_PARAMETER_SET=512 -DMLK_CONFIG_USE_NATIVE_BACKEND_ARITH -I"$UPSTREAM/mlkem")
gcc "${FLAGS[@]}" -c "$UPSTREAM/mlkem/mlkem_native.c" -o "$BUILD/native.o" 2> "$OUT/build.log"
gcc "${FLAGS[@]}" -c "$UPSTREAM/mlkem/mlkem_native_asm.S" -o "$BUILD/asm.o" 2>> "$OUT/build.log"
gcc "${FLAGS[@]}" isc009d/bench.c "$BUILD/native.o" "$BUILD/asm.o" -o "$BUILD/bench" 2>> "$OUT/build.log"
nm "$BUILD/bench" > "$OUT/symbols.txt"
objdump -dr "$BUILD/native.o" > "$BUILD/disasm.txt"
for s in ntt_avx2_asm invntt_avx2_asm polyvec_basemul_acc_montgomery_cached_k2_avx2_asm; do
  grep -q "$s" "$OUT/symbols.txt"
  grep "$s" "$BUILD/disasm.txt" >> "$OUT/native_calls.txt"
done
"$BUILD/bench" > "$OUT/timings.csv" 2> "$OUT/validation.log"
python3 isc009d/summarize.py "$OUT/timings.csv" > "$OUT/summary.json"
cat "$OUT/validation.log" "$OUT/summary.json"
