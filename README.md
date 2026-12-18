# divisor-sum-01

[![make.fun](https://img.shields.io/badge/make.fun-bounty-000000)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Fast Python divisor-sum solver for the make.fun bounty
**128 Big Numbers Divisor Sum: Fastest Python**:
https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

`main.py` (Python 3.13, stdlib only, deterministic) reads up to 128
integers below 2^62 from `/input` (or `$MAKEFUN_INPUT_DIR`) and writes
each sigma(X) to the matching `.out` in `/output` (or
`$MAKEFUN_OUTPUT_DIR`): trial division, deterministic Miller-Rabin,
perfect-square split, Brent Pollard rho with batched gcds.
