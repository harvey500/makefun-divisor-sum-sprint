"""Divisor sums for up to 128 integers below 2^62.

Small factors are stripped by trial division; what remains is split
with deterministic Miller-Rabin (the 7-base set exact below 2^64)
plus Brent's Pollard rho on fixed seeds, so runs are reproducible.
Sigma is the product of each prime power's geometric series.
"""

import os
from math import gcd

_sieve = bytearray(b"\x01") * 1000
_sieve[:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = bytes(len(_sieve[_i * _i :: _i]))
SMALL = [i for i in range(1000) if _sieve[i]]
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_cache = {}


def is_prime(n):
    for p in SMALL:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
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


def rho(n):
    seed = 1
    while True:
        y, c = seed + 1, seed + 2
        seed += 1
        g = span = prod = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(span):
                y = (y * y + c) % n
            done = 0
            while done < span and g == 1:
                ys = y
                for _ in range(min(128, span - done)):
                    y = (y * y + c) % n
                    prod = prod * abs(x - y) % n
                g = gcd(prod, n)
                done += 128
            span <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g


def factor(n, out):
    if n == 1:
        return
    hit = _cache.get(n)
    if hit is not None:
        out.extend(hit)
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    mark = len(out)
    factor(d, out)
    factor(n // d, out)
    _cache[n] = sorted(out[mark:])


_sigma_cache = {}


def sigma(x):
    cached = _sigma_cache.get(x)
    if cached is not None:
        return cached
    found = []
    rest = x
    for p in SMALL:
        if p * p > rest:
            break
        while rest % p == 0:
            found.append(p)
            rest //= p
    if rest > 1:
        factor(rest, found)
    found.sort()
    total = 1
    i = 0
    while i < len(found):
        p = found[i]
        series = power = 1
        while i < len(found) and found[i] == p:
            power *= p
            series += power
            i += 1
        total *= series
    _sigma_cache[x] = total
    return total


def solve(raw):
    nums = [int(t) for t in raw.split()]
    if not nums:
        return ""
    return "\n".join(str(sigma(x)) for x in nums[1 : nums[0] + 1]) + "\n"


def main():
    names = []
    if os.path.isdir("/input"):
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    if not names:
        import sys

        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    os.makedirs("/output", exist_ok=True)
    for name in names:
        with open(os.path.join("/input", name), "rb") as fh:
            payload = fh.read()
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
            fh.write(solve(payload))


if __name__ == "__main__":
    main()
