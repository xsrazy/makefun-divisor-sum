# Divisor Sum, Fast

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/xsrazy/makefun-divisor-sum/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/xsrazy/makefun-divisor-sum/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Computes sigma(X), the sum of all positive divisors, for up to 128
integers X below 2^62, reading `/input/<id>.in` and writing one exact
answer per line to `/output/<id>.out`.

## How it works

Each number is factored exactly, then sigma comes from the prime
exponents through the geometric-series formula. Factoring combines
deterministic Miller-Rabin primality testing for 64-bit integers,
peeling of small prime factors, a short Fermat pass that catches
semiprimes with close factors, and Brent's variant of Pollard rho
with batched gcd for the hard cases. The rho phases use a lagged
checkpoint, which timed fastest on balanced semiprimes. A fixed
random seed keeps every run byte-identical, and duplicate inputs are
answered from a cache.

## Run

```sh
python3 -P -s main.py
```

Python 3.13, standard library only. Input: first line N, then N
integers, one per line. Output mode is 0644.
