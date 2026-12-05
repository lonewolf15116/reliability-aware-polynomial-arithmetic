#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 verify_archive.py
PIN=0ba906cb14b1c241476134d7403a811b382ca498
UPSTREAM=${MLKEM_NATIVE_DIR:-"$HOME/isc009b-mlkem-native"}
if [[ ! -d "$UPSTREAM/.git" ]]; then git clone https://github.com/pq-code-package/mlkem-native.git "$UPSTREAM"; fi
if [[ -n "$(git -C "$UPSTREAM" status --porcelain)" ]]; then echo 'Upstream checkout is dirty; stopping.' >&2; exit 1; fi
git -C "$UPSTREAM" fetch origin tag v1.2.0
git -C "$UPSTREAM" checkout --detach "$PIN"
[[ "$(git -C "$UPSTREAM" rev-parse HEAD)" == "$PIN" ]]
[[ "$(git -C "$UPSTREAM" rev-parse 'v1.2.0^{commit}')" == "$PIN" ]]
for f in avx2 avx512f avx512dq; do grep -qw "$f" /proc/cpuinfo || { echo "CPU missing $f; stop, no silent substitute" >&2; exit 2; }; done
OUT=isc009b/results
[[ ! -e "$OUT" ]] || { echo "Results already exist. Preserve them before rerunning." >&2; exit 1; }
mkdir "$OUT"
BUILD=$(mktemp -d)
trap 'rm -rf "$BUILD"' EXIT
{ git rev-parse HEAD; git -C "$UPSTREAM" rev-parse HEAD; uname -a; lscpu; gcc --version; } > "$OUT/environment.txt"
FLAGS=(-O3 -march=native -DMLK_CONFIG_PARAMETER_SET=512 -DMLK_CONFIG_USE_NATIVE_BACKEND_ARITH -I"$UPSTREAM/mlkem")
# Do not use -DNDEBUG: validation is mandatory.
gcc "${FLAGS[@]}" -c "$UPSTREAM/mlkem/mlkem_native.c" -o "$BUILD/native.o" 2> "$OUT/build.log"
gcc "${FLAGS[@]}" -c "$UPSTREAM/mlkem/mlkem_native_asm.S" -o "$BUILD/asm.o" 2>> "$OUT/build.log"
gcc "${FLAGS[@]}" isc009b/bench.c "$BUILD/native.o" "$BUILD/asm.o" -o "$BUILD/bench" 2>> "$OUT/build.log"
nm "$BUILD/bench" > "$OUT/symbols.txt"
for s in ntt_avx2_asm invntt_avx2_asm polyvec_basemul_acc_montgomery_cached_k2_avx2_asm; do grep -q "$s" "$OUT/symbols.txt" || { echo "Missing native symbol: $s" >&2; exit 1; }; done
objdump -d "$BUILD/native.o" > "$BUILD/disasm.txt"
for s in ntt_avx2_asm invntt_avx2_asm polyvec_basemul_acc_montgomery_cached_k2_avx2_asm; do objdump -dr "$BUILD/native.o" | grep "$s" >> "$OUT/native_calls.txt" || { echo "Missing native relocation/call: $s" >&2; exit 1; }; done
"$BUILD/bench" > "$OUT/timings.csv" 2> "$OUT/validation.log"
python3 isc009b/summarize.py "$OUT/timings.csv" > "$OUT/summary.json"
cat "$OUT/validation.log" "$OUT/summary.json"
