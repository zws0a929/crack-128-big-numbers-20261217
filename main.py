"""Crack 128 Big Numbers: fastest pure-Python prime factorisation.

Reads the single case file in /input (N, then N integers up to 2^62-1)
and writes, for each integer, its prime factors in non-decreasing order
to the matching file in /output.  Strategy, tuned for least CPU time:

* strip small prime factors with one gcd against a primorial chunk,
  which removes the smooth part of most numbers almost for free;
* deterministic Miller-Rabin for 64-bit integers (the seven known
  bases) so primes are recognised without any rho work;
* Pollard's rho with Brent's cycle search and batched gcd for the
  remaining hard composites (semiprimes with large factors);
* results are memoised, since batches may repeat a value.
"""

import os
from math import gcd

# Deterministic Miller-Rabin bases for every integer below 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# Primes up to 100 and their product in chunks that stay below 2^62,
# so one gcd per chunk finds every small factor at once.
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
          59, 61, 67, 71, 73, 79, 83, 89, 97)
_CHUNKS = []
_acc = 1
for _p in _SMALL:
    if _acc > (1 << 62) // _p:
        _CHUNKS.append(_acc)
        _acc = 1
    _acc *= _p
_CHUNKS.append(_acc)


def is_prime(n):
    """Deterministic primality test for n < 2^64."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """One non-trivial factor of composite n, via Brent's rho."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    # Deterministic pseudo-random starts derived from n itself, so a
    # retry after a degenerate run still explores fresh polynomials.
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
        y = seed % n
        c = (seed >> 17) % (n - 1) + 1
        m = 192
        g = 1
        r = 1
        q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Degenerate polynomial: loop with the next seed.


def _factor_into(n, out):
    """Append the prime factors of n (unsorted) to out."""
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


_cache = {}


def factor_line(n):
    """The output line for n: prime factors, non-decreasing, spaced."""
    hit = _cache.get(n)
    if hit is not None:
        return hit
    rest = n
    factors = []
    for chunk in _CHUNKS:
        g = gcd(rest, chunk)
        while g > 1:
            for p in _SMALL:
                while rest % p == 0:
                    factors.append(p)
                    rest //= p
            g = gcd(rest, chunk)
        if rest == 1:
            break
    if rest > 1:
        _factor_into(rest, factors)
    factors.sort()
    line = " ".join(map(str, factors))
    _cache[n] = line
    return line


def main():
    names = [f for f in os.listdir("/input") if f.endswith(".in")]
    names.sort()
    with open(os.path.join("/input", names[0]), "rb") as fh:
        data = fh.read().split()
    numbers = list(map(int, data))
    count = numbers[0] if numbers else 0
    values = numbers[1:1 + count]
    text = "\n".join(factor_line(v) for v in values) + "\n"
    out_name = names[0][:-3] + ".out"
    fd = os.open(os.path.join("/output", out_name),
                 os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    with os.fdopen(fd, "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
