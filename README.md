# Crack 128 — factorisation in plain Python

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Hambaliii/crack128-01/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Hambaliii/crack128-01/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Every input number gets broken down into its prime factors.
The whole program runs on one core, uses only the standard
library, and never relies on chance, so the same input always
produces the same output.

## How the work is split

Small factors come off first. Two precomputed products — one holding the primes up to 47, the other the primes from 53 to 997 — let a single greatest-common-divisor call reveal whether any of those primes divide the number, and only then does the code divide them out one by one.

Whatever survives goes through a deterministic Miller–Rabin test whose witness sets are proven exact below 2^64, so primality is decided without any guessing. Composite leftovers are first checked for being a perfect power, which collapses cases like a squared large prime instantly.
Anything still standing is split with Pollard's rho in Brent's variant: the quadratic walk batches its gcd work in blocks of 256 steps, unrolls the inner loop eightfold, replays a block step by step when a batch overshoots, and swaps to the next polynomial if a window grows past 2^19 without yielding a divisor.
Pieces are handled on an explicit stack, repeated inputs reuse a cached answer, and each result is sorted before printing.

## Running it

    MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 main.py

Without those variables the program reads from `/input` and
writes to `/output`.

## Input and output

The input file (the single `*.in` file in the input directory) starts with a count N between 1 and 128, followed by N integers, each between 2 and 2^62 − 1.
The output file shares the input's stem with an `.out` suffix and holds N lines; line i lists the prime factors of the i-th number in non-decreasing order, separated by single spaces.

## Determinism and timing

There is no randomness anywhere: witness lists, polynomial shifts and batch sizes are all fixed, and no threads or extra processes are spawned.
The design targets the server budget of 0.75 seconds per test on a single CPU, with the bundled examples finishing far inside that bound locally.
