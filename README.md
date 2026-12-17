# Divisor Sum Sprint: Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lerrboyy/divisor-sum-sprint-20261217/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lerrboyy/divisor-sum-sprint-20261217/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of divisors sigma(X) for up to 128 integers X in [2, 2^62),
in pure Python 3.13 (standard library only), built for least CPU time.

## How it works

- One primorial gcd (product of the primes up to 47) strips small
  factors: a single C-level gcd replaces a trial-division loop, and
  only numbers that actually have a small factor pay for dividing it
  out with its full exponent.
- Size-tiered deterministic Miller-Rabin proves primes with the fewest
  proven bases for the size at hand (2, 7, 61 below 2^32; the first
  five primes below 2,152,302,898,747; the 7-base set that decides
  everything below 2^64 above that). Strong pseudoprimes and
  Carmichael numbers are judged correctly at every size.
- Perfect-square and perfect-cube shortcuts (exact integer roots;
  floats only seed the cube candidate) bypass Pollard rho on squares
  of large primes and semiprimes.
- Pollard-Brent splits the rest, with a benchmark-tuned batched gcd:
  batch width grows with the search radius, and the difference
  product is reduced mod n only every 16 steps. A deterministic
  constant ladder (c = 1, 2, 3, ...) handles inputs where one
  polynomial closes without a factor. No randomness anywhere, so
  repeated runs are byte-identical.
- Sigma is assembled exactly (it can exceed 2^64) from prime
  exponents, with a direct X+1 fast path for prime inputs and a cache
  for repeated values.

## I/O

Reads the single file in `/input` (`MAKEFUN_INPUT_DIR` when set):
line 1 is N, then N lines each holding one X. Writes one sigma(X)
per line, in input order, to the matching `.out` file in `/output`
(`MAKEFUN_OUTPUT_DIR` when set).
