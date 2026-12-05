# Reliability-aware adaptive polynomial arithmetic

**Research archive — preliminary, unpublished; publication HOLD.**

The current investigation concerns SIMD verification, sparse error repair, and exact fallback for approximate polynomial products. The historical prime-morph and inverse-spectral studies motivated this work but do not establish a new cryptosystem or a physical quantum/photonic acceleration result.

## Repository map

| Stage | Directory | Scope / disposition |
|---|---|---|
| PM-001 | `prime_morph/` | Nonlinear phase pilot; no demonstrated predictive advantage |
| PM-002 | `pm002/` | Quadratic interference; known Gauss-sum identity |
| PM-003 | `pm003/` | Idealized mirage-inspired projection; no physical device |
| PM-004 | `pm004/` | Numerical confined-corral response; no demonstrated prime advantage |
| PM-005 | `pm005/` | Modular-square graph spectral characterization; no demonstrated efficiency advantage |
| ISC-001 | `isc001/` | Spectral disclosure audit; rejected candidate |
| ISC-002 | `isc002/` | Restricted endpoint resolvent; rejected candidate |
| ISC-003 | `isc003/` | Digit slicing and simulated noisy FFT convolution |
| ISC-004 | `isc004/` | Hypothetical photonic break-even model |
| ISC-005 | `isc005/` | Selective single-coefficient repair under synthetic Gaussian noise |
| ISC-006 | `isc006/` | Local NTT comparison; verification bottleneck |
| ISC-007 | `isc007/` | Parallel finite-field verification and derivative-based repair |
| ISC-008 | `isc008/` | Synthetic fault validation and repeated local benchmark |

Original packages and generated binaries are preserved in `archive/`. Binaries are historical, platform-specific outputs, not recommended for execution. Build reviewed source instead. `MANIFEST.json` records original locations, byte lengths and SHA-256 digests. `verify_archive.py` checks the preserved content. Git history is a retrospective import, not contemporaneous experiment commits.

## Latest recorded evidence (ISC-008)

The archived summary reports 10,800 synthetic fault trials with zero wrong final outputs, and median verifier times of approximately 5.232 us (scalar) and 1.038 us (SIMD). These are reported local measurements, not independent hardware replication. The adaptive path excludes analogue computation, secure randomness generation and side-channel protection. Weighted median cost proxies are not actual end-to-end workload timings. See `isc008/summary.json`, raw CSVs and the stage README for definitions.

The project does not establish new cryptographic security, physical photonic speedups, superiority to optimized third-party NTT, or scientific novelty. The implementation is experimental and must not be used for production cryptography.

## Reproduction

Verify the immutable import first: `python verify_archive.py`. Run experiments in a separate copy or worktree because Python scripts write results in place. Python dependencies used by the historical scripts include NumPy, SciPy, scikit-learn and Matplotlib; original exact versions are not recorded here. C experiments require GCC, and ISC-007/008 require AVX-512F-capable x86-64 hardware (see stage instructions). The benchmark random points are deterministic for testing, not deployment. See `isc007/README.md` and `isc008/README.md`.

## Next gate: ISC-009 (not executed)

Challenge the result against a pinned, optimized third-party polynomial multiplication baseline (including cached/NTT-domain operands), account for all verifier/repair/fallback work and fresh uniform random-point generation, and measure actual mixed-workload timings and uncertainty on independent hardware. Audit candidate bounds, modular aliasing, timing/power leakage, and prior work before any manuscript submission. Do not claim an RSA replacement or post-quantum security for the experimental implementation.

No publication, release, license selection or independent scientific certification is implied by this archive.
