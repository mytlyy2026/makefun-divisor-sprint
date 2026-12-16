# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/mytlyy2026/makefun-divisor-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/mytlyy2026/makefun-divisor-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the [make.fun](https://make.fun) bounty [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads up to 128 integers
X (2 <= X < 2^62) and prints sigma(X), the sum of all positive divisors
of X, one per line. It strips small factors with a primorial batch gcd,
proves primality with a deterministic Miller-Rabin set for < 2^64,
takes perfect-power and close-prime shortcuts, then splits hard
composites with Pollard p-1 and Brent's Pollard rho before applying the
sigma formula.

Run: `python3 main.py` (reads `$MAKEFUN_INPUT_DIR/<id>.in`, writes
`$MAKEFUN_OUTPUT_DIR/<id>.out`; falls back to `/input` and `/output`).
