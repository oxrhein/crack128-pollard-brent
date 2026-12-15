# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/oxrhein/crack128-pollard-brent/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/oxrhein/crack128-pollard-brent/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-Python batch factorer for up to 128 integers below 2^62.

Pipeline per number:

1. One gcd against the primorial of the primes ≤ 100 strips every small
   factor (the gcd runs in C).
2. A perfect-square check (`math.isqrt`) splits prime squares instantly.
3. Deterministic Miller–Rabin for < 2^64 (Sinclair's 7 bases, cheaper
   proven base sets below their thresholds) proves large primes;
   `pow(a, d, n)` is C-coded.
4. Pollard–Brent with batch gcd (one gcd per 128 rho steps) splits the
   remaining composites, with fixed polynomial constants so repeated
   runs write identical bytes.

A hard internal deadline guarantees one output line per input.

Local benchmarks (Python 3.12, in-process): the public `p2-full` case
(128 numbers) factors in ~47 ms; a synthetic spec-worst batch
(5 semiprimes of two ~2^31 primes, 11 of two ~2^26 primes, 60 primes
near 2^62, smooth numbers) in ~126 ms — well under the 0.75 s cap.

Reads the single `/input/<id>.in` case (or `$MAKEFUN_INPUT_DIR`) and
writes `/output/<id>.out` (or `$MAKEFUN_OUTPUT_DIR`); with no mounted
case it reads stdin and prints, for the public sample check.
