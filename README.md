# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aam110/makefun-crack128-20261215/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/aam110/makefun-crack128-20261215/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor batches of up to 128 integers below 2^62 into primes, least CPU
time wins.

## How it works

`main.py` (Python 3.13, standard library only) reads the single
`/input/<id>.in` file and writes prime factors, in non-decreasing
order, to `/output/<id>.out` (honouring `MAKEFUN_OUTPUT_DIR`).

The factorer is built for the test mix — mostly primes, smooth
numbers, small-prime times large-prime, a few hard semiprimes, and
pseudoprime traps:

- **Small factors** are stripped with one C-speed gcd against a
  primorial (product of the primes below 1000), then located by chunk
  gcds. A second primorial (primes 1000–10000) is consulted only for
  numbers already known composite, so primes never pay for it.
- **Primality** is deterministic and size-tiered: Miller–Rabin bases
  2, 7, 61 below 4,759,123,141 and the first seven prime bases below
  2^38; above that a Baillie–PSW test (strong Miller–Rabin base 2
  plus a strong Lucas test with Selfridge parameters), proven exact
  for every n < 2^64 and faster than seven Miller–Rabin bases at
  that size. Strong pseudoprimes to small base sets and Carmichael
  numbers are judged correctly.
- **Hard composites** fall to Pollard's rho with Brent cycle search
  and batched gcd every 128 steps, with fixed seeds so two runs write
  identical bytes.
- Perfect squares split via `isqrt`, and duplicate inputs are cached.
