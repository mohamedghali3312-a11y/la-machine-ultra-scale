# La Machine — Ultra-Scale Computational Number Theory & Lean 4 Certification

[![Verify La Machine Ultra-Scale C99/OpenMP & Lean 4 Pipeline](https://github.com)](https://github.com)
[![License: MIT](https://shields.io)](LICENSE)

**High-Scale C99/OpenMP Numerical Kernels & Pure Lean 4 Certificate Verification for $O(1)$ Primorial Sieving, Colossal Abundant Towers, and Goldbach Error Bounds**

## Overview

This repository extends *La Machine* to ultra-high computational scales while preserving constant $O(1)$ memory footprints for primorial sieving and hardware-directed IEEE-754 interval bounds, coupled with automated formal verification in **pure Lean 4** (zero external Mathlib dependencies, zero `sorryAx`):

1. **Level-1 Cache $V_5 = 30\,030$ Mirror Wheel & 4096-Bit Prime Filtering (`src/primorial_v5_4096bit_bench.c` $\rightarrow$ `PrimorialV5Cert.lean`):** Uses a $5\,760$-byte L1-resident mirror jump table ($r \leftrightarrow 30\,030 - r$) paired with a 64-bit cofactor GCD filter $W_{6..15} = 20\,041\,508\,178\,511$, eliminating **86.91%** of composite candidates without division on 4096-bit integers.
2. **Colossal Abundant Tower up to $10^6$ Primes (`src/robin_ca_tower_1e6_primes.c` $\rightarrow$ `RobinTower1e6Cert.lean`):** Evaluates Robin's criterion $R(N) = \sigma(N)/(N \ln \ln N) < e^\gamma$ using hardware-directed IEEE-754 rounding (`<fenv.h>`) across Colossal Abundant checkpoints up to the $1\,000\,000$-th prime ($p = 15\,485\,863$, $N \approx 10^{6.72 \times 10^6}$).
3. **Parallel Goldbach Partition Counting & Hardy–Littlewood Error (`src/goldbach_error_openmp_1e9.c` $\rightarrow$ `GoldbachErrorCert.lean`):** Computes exact Goldbach representations $G_{\text{real}}(N)$ via OpenMP bit-packed sieving up to $N = 10^8$ and certifies bounded relative error against the Hardy–Littlewood singular series prediction $G_{\text{HL}}(N)$.

## Build & Reproduction

```bash
# 1. Compile and execute all three C99/OpenMP kernels
gcc -O3 -Wall -Wextra -fopenmp src/primorial_v5_4096bit_bench.c -o bench_v5 && ./bench_v5
gcc -O3 -Wall -Wextra -fopenmp -frounding-math src/robin_ca_tower_1e6_primes.c -o robin_ca -lm && ./robin_ca
gcc -O3 -Wall -Wextra -fopenmp src/goldbach_error_openmp_1e9.c -o goldbach_1e8 -lm && ./goldbach_1e8

# 2. Verify all generated Lean 4 certificates
lake build
```

## Author

* **Mohamed Ghali** — Independent Researcher, France — ORCID: [`0009-0006-3364-5341`](https://orcid.org)
