# divisor-sum-01

[![make.fun](https://img.shields.io/badge/make.fun-bounty-000000)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

A fast Python divisor-sum solver for the make.fun bounty
**128 Big Numbers Divisor Sum: Fastest Python**:
https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

`main.py` (Python 3.13, standard library only) reads up to 128
integers below 2^62 from the single file in `/input` (or
`$MAKEFUN_INPUT_DIR`) and writes each number's sum of all positive
divisors, one line per number, to the matching `.out` file in
`/output` (or `$MAKEFUN_OUTPUT_DIR`).

Per number it strips small prime factors by trial division, tests the
remainder with a deterministic Miller-Rabin for 64-bit integers, takes
perfect squares apart by their root, and splits anything still
composite with Brent's variant of Pollard's rho with batched gcds.
Sigma is the product over prime powers p^e of (p^(e+1) - 1) / (p - 1).
No network, no randomness: every run is byte-identical.
