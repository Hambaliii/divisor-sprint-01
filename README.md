# Divisor Sum Sprint — Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Hambaliii/divisor-sprint-01/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Hambaliii/divisor-sprint-01/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

This program computes sigma(X), the sum of all positive divisors of X, for
every integer X in the input file, using only the Python standard library.
The input is a single `*.in` file in `/input` whose first value is N,
followed by N integers X with 2 <= X <= 2^62 - 1. The program writes one
sigma(X) per line, in input order, to `/output/<same-id>.out`. Repeated
values of X are answered from a cache, and the output is byte-identical
across runs.

Each X is factored exactly, and sigma is then assembled from the prime
factorization with the geometric-sum formula, so every result is exact
integer arithmetic with no approximation. Small factors are stripped first
by gcd tests against primorial chunks covering all primes up to 1000.
Remaining cofactors are tested with a deterministic Miller-Rabin test whose
seven bases are proven correct for all integers below 2^64; perfect squares
and odd perfect powers are split directly. Hard composite cofactors are
split by an interleaved strategy: a cheap Pollard p-1 stage (B1 = 2000), a
short Pollard-Brent rho budget that catches small factors, p-1 extensions
to B1 = 6000 and B1 = 12000, and finally Pollard-Brent rho resumed from the
budgeted walk so no steps are repeated. Brent's inner loops are unrolled
with batch gcd accumulation, and all randomness is replaced by
deterministic splitmix64 seeding derived from the number being factored.

## Run

```
python3 -P -s main.py
```

The program reads the single `*.in` file in `/input` and writes the
corresponding `*.out` file to `/output`. It takes no command-line
arguments and works from any current directory.
