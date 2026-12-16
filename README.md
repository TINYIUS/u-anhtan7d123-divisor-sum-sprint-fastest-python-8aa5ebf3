# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/TINYIUS/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/TINYIUS/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python": for up to
128 integers X (2 ≤ X ≤ 2^62 − 1) print σ(X), the exact sum of all positive
divisors, one per line.

Approach: factor first, then σ = ∏ (p^(e+1) − 1)/(p − 1) in exact integer
arithmetic. Small factors below 1000 are stripped with a few primorial gcds;
primality is deterministic Miller-Rabin with size-tiered base sets; perfect
squares split via isqrt; remaining composites go through Brent's Pollard rho
with batched gcd and deterministic seeds. Repeated values are cached.
