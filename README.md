# crack128-01 — fastest Python factorer for 128-bit-range integers

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Hambaliii/crack128-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Hambaliii/crack128-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Bounty: https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

## What it does

`main.py` factors up to 128 integers (each `2 <= X <= 2^62 - 1`) per run.

- Input: the single `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`).
  First token is the count, followed by that many integers.
- Output: `<id>.out` in `MAKEFUN_OUTPUT_DIR` (default `/output`), one line
  per input integer: its prime factors in non-decreasing order,
  space-separated, repeated by multiplicity.
- Pure standard library, deterministic (byte-identical output across runs),
  no dependence on the working directory.

## How it works

1. **Small-factor stripping** — two primorial gcd levels (primes ≤ 47, then
   primes 53–1000). One `gcd` per level finds whether any small factor is
   present; only then are individual primes divided out. A remainder below
   10⁶ after stripping is necessarily prime.
2. **Primality** — deterministic Miller–Rabin with size-tiered base sets:
   `{2, 7, 61}` below 4,759,123,141, the first seven primes below
   341,550,071,728,321, and the 7-base set
   `{2, 325, 9375, 28178, 450775, 9780504, 1795265022}` valid for all
   `n < 2^64`. Known-composite remainders are never re-tested.
3. **Perfect powers** — exact integer-root tests (isqrt for squares,
   float-seeded roots with exact correction for higher prime exponents)
   resolve prime powers instantly instead of sending them to rho.
4. **Pollard–Brent rho** — batch-gcd Brent cycle search (batch 128,
   product accumulated mod `n` every 4 steps, unrolled inner loops,
   deterministic `c = 1, 2, 3, …` restart sequence) splits the remaining
   hard composites.
5. **Scheduling** — duplicates are cached. Perfect powers are factored
   serially; a fork pool is used only when the estimated rho work
   (≈ Σ 2^(bit_length/4) iterations) would threaten the wall-clock budget,
   with largest remainders started first. Serial execution otherwise,
   since it has lower CPU overhead.

## Measured local timings

End-to-end subprocess runs (best of 3) on a CPU-throttled VM (4 vCPUs,
~1.5 shared cores), so wall times are pessimistic; CPU time is the
stable figure. Every batch was verified by an independent checker
(product equals input, every factor prime under a separate
Miller–Rabin, non-decreasing order).

| batch | wall | CPU |
|---|---|---|
| 128 primes near 2⁶² | 0.185 s | 0.050 s |
| 128 mixed (small, semiprime, prime powers, duplicates) | 0.405 s | 0.132 s |
| 32 hard semiprimes (both factors ~2³¹) | 1.184 s | 0.704 s |
| 128 hard semiprimes (both factors ~2³¹) | 3.665 s | 2.862 s |
| single prime near 2⁶² | 0.088 s | 0.034 s |
| single hard semiprime (~2³¹ × ~2³¹) | 0.288 s | 0.078 s |
| 2⁶² − 1 | 0.111 s | 0.049 s |
| 999999937² | 0.102 s | 0.035 s |
| 1000003³ | 0.096 s | 0.031 s |
| 2⁶¹ | 0.103 s | 0.033 s |

The speed pass behind these numbers: tiered Miller–Rabin bases,
removal of a duplicate primality test on known-composite remainders,
two-level primorial stripping, perfect-power pre-checks before the
pool decision, a sub-10⁶ prime fast path, and work-estimated pool
scheduling. Together they cut mixed-batch CPU by ~36% versus the
first version (0.205 s → 0.132 s); rho-bound batches are unchanged
within noise, as the Brent inner loop was already at the CPython
floor (~24 ms per 2³¹×2³¹ semiprime).
