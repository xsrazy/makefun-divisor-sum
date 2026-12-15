#!/usr/bin/env python3
"""Sigma(X) for up to 128 integers below 2^62.

Deterministic Miller-Rabin for 64-bit integers, small-factor peeling,
a short Fermat pass for close factors, and Brent's variant of Pollard
rho for everything else.  Standard library only.
"""
import os
import random
from math import gcd, isqrt

RNG = random.Random(0x5EED1234)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=251):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(3, limit + 1, 2) if sieve[i]]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def fermat(n, steps=16):
    """Return a factor when n = p*q with p, q close together."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    for _ in range(steps):
        b2 = a * a - n
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b
        a += 1
    return None


def brent_rho(n):
    """One nontrivial factor of composite odd n (Brent, batched gcd).

    Each power-of-two phase checkpoints x, advances r steps, then
    walks r more accumulating the product of (x - y), taking one
    gcd per batch of 128.  A/B timing on balanced semiprimes showed
    this lagged-checkpoint form beats comparing against the phase
    start directly, and a modular product beats a raw one.
    """
    randrange = RNG.randrange
    while True:
        y = randrange(1, n)
        c = randrange(1, n)
        g = r = q = 1
        x = ys = 0
        while g == 1 and r <= 131072:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                for _ in range(step):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += step
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        # Degenerate polynomial or runaway r: retry with fresh values.


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = fermat(n) or brent_rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    twos = (x & -x).bit_length() - 1
    if twos:
        fac[2] = twos
        x >>= twos
    for p in SMALL:
        if p * p > x:
            break
        while x % p == 0:
            fac[p] = fac.get(p, 0) + 1
            x //= p
    if x > 1:
        factor(x, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    name = names[0]
    with open(os.path.join("/input", name)) as fh:
        nums = [int(t) for t in fh.read().split()]
    values = nums[1 : 1 + nums[0]]
    cache = {}
    lines = []
    for v in values:
        if v not in cache:
            cache[v] = sigma(v)
        lines.append(str(cache[v]))
    os.makedirs("/output", exist_ok=True)
    out_path = os.path.join("/output", name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
