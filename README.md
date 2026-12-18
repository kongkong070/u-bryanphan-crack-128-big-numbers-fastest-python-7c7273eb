# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/kongkong070/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/kongkong070/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

`main.py` factors up to 128 integers below 2^62, reading the single
`/input/<id>.in` file and writing prime factors in non-decreasing order,
one line per number, to `/output/<id>.out`.

Approach: one gcd against the primorial of the primes up to 1000 strips
all small factors at once; a deterministic Miller-Rabin test (bases
2, 7, 61 below 2^32, and the seven-base set proven below 2^64 above
that) decides primality, so strong pseudoprimes and Carmichael numbers
are handled; a perfect-square check splits prime squares instantly;
Pollard's rho with Brent's cycle search, a gcd every 64 steps, and
unrolled inner loops splits the rest. Fully deterministic, standard
library only.

Verified against all four public examples (brief, edges, practice,
full 128-number test), byte-identical across repeated runs.
