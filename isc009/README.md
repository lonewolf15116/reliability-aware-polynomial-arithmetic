# ISC-009 — Partial baseline challenge and exact FP32 control

Status: HOLD. Baseline source: archived ISC-007 code at da2d3f72e77d3b3f72d2aacc522b8a1ac7f05e34. Original archive unchanged. This is not independent replication, a publication-ready result, or a physical accelerator benchmark.

## Reproduction
Place this directory next to isc007 in the original repository. Linux x86-64 with AVX-512 and AVX2, GCC, `-O3 -march=native`. From isc009:

```
gcc -O3 -march=native challenge.c -o /tmp/isc009_challenge
/tmp/isc009_challenge > timings_new.csv
gcc -O3 -march=native exact_fp32.c -o /tmp/isc009_fp32
/tmp/isc009_fp32 > fp32_timings_new.csv
```

Each C run validates 256 cases and uses 15 rotated timing batches, 2048 operations per mode per batch. Challenge modes: 0 original full NTT, 1 cached NTT, 2 custom partial AVX2 full, 3 custom cached, 4 adaptive acceptance, 5 repair, 6 fallback using custom full. FP32 modes: 0 full NTT, 1 cached, 2 FP32 ordinary convolution then exact fold. FP32 uses bounded signed small-secret inputs; exactness follows from 256*1664*3 < 2^24. It does not apply unchanged to arbitrary full-range operands or FFT intermediates. Verification overhead and potential fault tolerance are not included in the exact FP32 path.

Go check: the supplied test is for Go 1.23.2's internal crypto/internal/mlkem768 package. Run using a writable copy of that Go installation or `go test -overlay` mapping a test file in that package to go_challenge_test.go (requires the same version/package layout). `go test crypto/internal/mlkem768 -run '^$' -bench '^BenchmarkISC009$' -benchtime=50ms -count=5 -cpu=1`. Inputs already converted to canonical residues, not a matched representation. This portable library is not an optimised assembly baseline.

Ando and Nakashima, arXiv:2609.28904, https://arxiv.org/abs/2609.28904: exact FP32 decomposition for eight-stage cyclic NTT on CGLA. Not the seven-stage ML-KEM negacyclic multiplication. Their reported FPGA latency/ASIC projection are not matched to our software results. Abstract supplied by user and bibliographic search; full paper not audited.

Pending: pinned mlkem-native AVX2 comparison (network access blocked in execution environment); fresh secure randomness and side channels; matched workload means, not weighted medians. Keep publication on HOLD. No claim of novelty or new discovery.
