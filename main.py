from math import gcd, isqrt, prod
from random import Random
from pathlib import Path
from functools import cache

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
SMALL = tuple(p for p in range(3, 258, 2)
              if all(p % d for d in range(3, isqrt(p) + 1, 2)))
SMALL_PRODUCT = prod(SMALL)
rng = Random(42)


@cache
def prime(n):
    if n < 2 or not n & 1:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        a %= n
        if not a:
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


def split(n):
    # Cheap shortcut for close factors.
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(16):
        b = isqrt(b2)
        if b * b == b2 and 1 < a - b < n:
            return a - b
        b2 += 2 * a + 1
        a += 1

    while True:
        y = rng.randrange(1, n)
        c = rng.randrange(1, n)
        r = 1
        g = 1
        while g == 1 and r <= 131072:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                m = min(128, r - k)
                for _ in range(m):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            for _ in range(m):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if 1 < g < n:
            return g


@cache
def factors(n):
    if n == 1:
        return ()
    if prime(n):
        return (n,)
    r = isqrt(n)
    if r * r == n:
        return factors(r) * 2
    d = split(n)
    return factors(d) + factors(n // d)


@cache
def sigma(n):
    result = 1
    shift = (n & -n).bit_length() - 1
    n >>= shift
    result = (2 << shift) - 1
    if gcd(n, SMALL_PRODUCT) > 1:
        for p in SMALL:
            if n % p == 0:
                term = power = 1
                while n % p == 0:
                    n //= p
                    power *= p
                    term += power
                result *= term
            if n == 1:
                return result
    counts = {}
    for p in factors(n):
        counts[p] = counts.get(p, 0) + 1
    for p, e in counts.items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    src = next(Path('/input').glob('*.in'))
    data = list(map(int, src.read_bytes().split()))
    dst = Path('/output') / (src.stem + '.out')
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(''.join(f'{sigma(x)}\n' for x in data[1:1 + data[0]]),
                   encoding='ascii')
    dst.chmod(0o644)


if __name__ == '__main__':
    main()
