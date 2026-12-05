# ISC-009B — Candidate baseline challenge (execution pending)

Frozen project baseline: `38ea51d1d055b45c5f7fff28c2dd1c4f7da401f7`.
Third-party baseline: pq-code-package/mlkem-native v1.2.0, `0ba906cb14b1c241476134d7403a811b382ca498`, resolved from GitHub tag. Source: https://github.com/pq-code-package/mlkem-native/tree/0ba906cb14b1c241476134d7403a811b382ca498.

## Design
- ML-KEM-512 K=2 polynomial vector dot product in Z_3329[x]/(x^256+1); both operands in ordinary coefficient form for full path, b NTT and mulcache already prepared for cached path. Includes input conversion and output canonicalization. All outputs are the same 256 canonical residues.
- Native path uses the upstream internal vector NTT, reduction of first operand, multiplication cache, cached Montgomery base multiplication, inverse NTT and reduction. The upstream custom NTT ordering remains internal.
- Hybrid path uses the unchanged ISC-007 verifier and repair routines on two ordinary integer convolution candidates; on failed verification recompute the entire dot product using the matching native path. Candidate generation excluded (optimistic lower bound). No verifier-side operand caching implemented.
- Clean and synthetic mixed dot workloads (60% clean / 30% one +1 error / 10% two cancelling errors in one component; actual path counts reported). Not claimed representative of physical faults. Four extreme inputs and 252 synthetic small-secret input pairs. Seed inherited from ISC-007. Fresh getrandom points for live path; pre-generated points for diagnostic path only. No timing independence or side-channel protection claimed.
- Independent schoolbook oracle, assertions enabled. 256 cases validated for both native paths and all combinations of cache state, verification randomness and fault scenario before timing. 21 rotated batches x 1024 operations per mode, 10 modes. Times are measured batch means and paired differences, not weighted medians.
- Eight uniform independent points in F_(2^31-1) per candidate, degree <=510; bounded coefficient range ensures wrong candidates are nonzero modulo p. At most four verification attempts per dot, union bound <= 4*(510/(2^31-1))^8, ~174 bits under trusted-verifier assumptions. Not KEM security.

## Predeclared screening decision
Correctness or build/backend check failure => HOLD. Primary comparison: live-randomness mixed workload, cached native baseline. If mean remaining candidate latency budget <=0, STOP this tested pipeline as acceleration candidate in that setting. A positive budget in >=19/21 paired batches and mean >=10% of baseline is a conservative screening condition only, not proof of acceleration. Report other comparisons including clean/full and pre-generated diagnostics regardless of outcome. If between thresholds, HOLD. No significance or publication claim from single host; subsequent validation would need a real candidate generator, independent replication, and security analysis. No tuning after observing primary results without a new version.

## Execution
Linux x86-64 / WSL2 with GCC, Python 3, Git, binutils, AVX2 and AVX-512F/DQ. Extract this directory alongside isc007. Run `bash isc009b/run.sh` from project root. It verifies historical hashes, fetches pinned dependency into `$HOME/isc009b-mlkem-native` (override MLKEM_NATIVE_DIR), compiles, checks symbols and relocations, validates, then writes new files to isc009b/results. A failed or existing result directory is not overwritten. Keep logs; no automatic Git commit or push. Native symbol and relocation checks are evidence of compilation/linkage, not dynamic tracing. Inspect any runtime fallback if suspected.

Status: harness designed from pinned upstream headers; upstream source download/build blocked in assistant runtime by DNS. Not tested against actual upstream implementation yet. No ISC-009B timing results claimed. No old source or results edited. The toolchain and CPU of the user's machine will determine whether this exact build runs.
