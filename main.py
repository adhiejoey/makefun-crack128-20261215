#!/usr/bin/env python3
"""Factor up to 128 integers < 2^62, fastest stdlib-only Python.

Trial division by small primes, deterministic Miller-Rabin (first 12 prime
bases, exact below 3.18e23 > 2^62), Pollard rho with Brent cycle search and
batched gcd. Reads $MAKEFUN_INPUT_DIR/<id>.in (default /input) and writes
<id>.out to $MAKEFUN_OUTPUT_DIR (default /output); with no input file it
reads stdin and writes stdout (the listing's sample check).
"""
import os
import sys
from math import gcd, isqrt

# Primes below 1000, sieved once at import (microseconds, no file I/O).
_sieve = bytearray(b"\x01") * 1000
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i:: _i] = b"\x00" * len(_sieve[_i * _i:: _i])
SMALL = [i for i in range(1000) if _sieve[i]]
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


_seed = 88172645463325252


def _rand(n):
    # xorshift64* with a fixed seed: same input, same rho path, same bytes out.
    global _seed
    x = _seed
    x ^= x >> 12
    x ^= (x << 25) & 0xFFFFFFFFFFFFFFFF
    x ^= x >> 27
    _seed = x
    return ((x * 2685821657736338717) & 0xFFFFFFFFFFFFFFFF) % n


def rho(n):
    """One nontrivial factor of composite n (Brent + batched gcd)."""
    if n % 2 == 0:
        return 2
    while True:
        y = _rand(n)
        c = _rand(n - 1) + 1
        m = 128
        g = r = q = 1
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
        # Unlucky polynomial (g == n): retry with a fresh y and c.


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


_cache = {}


def solve_one(n):
    hit = _cache.get(n)
    if hit is not None:
        return hit
    m = n
    out = []
    for p in SMALL:
        if p * p > m:
            break
        while m % p == 0:
            out.append(p)
            m //= p
    if m > 1:
        rest = []
        factor(m, rest)
        out += rest
        out.sort()
    line = " ".join(map(str, out))
    _cache[n] = line
    return line


def solve(data):
    nums = data.split()
    if not nums:
        return ""
    n = int(nums[0])
    return "\n".join(solve_one(int(x)) for x in nums[1:1 + n]) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    name = None
    if os.path.isdir(in_dir):
        for f in sorted(os.listdir(in_dir)):
            if f.endswith(".in"):
                name = f
                break
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
