"""Fast factorer for up to 128 integers below 2**62.

Strategy, in order for each number:
  1. One gcd against the primorial of the primes up to 1000 strips every
     small prime factor (with multiplicity) in a single C-level operation
     instead of 168 trial divisions in Python.
  2. A deterministic Miller-Rabin test decides primality of what is left:
     bases (2, 7, 61) below 2**32, and the seven-base set
     (2, 325, 9375, 28178, 450775, 9780504, 1795265022) which is proven
     for every integer below 2**64, so strong pseudoprimes to small bases
     and Carmichael numbers are still judged composite.
  3. A perfect-square check (isqrt) splits prime squares instantly.
  4. Pollard's rho with Brent's cycle search and a gcd only every 64
     steps splits everything else; the parts recurse through steps 2-4
     (they inherit coprimality to the primorial, so step 1 is skipped).

Everything is deterministic: fixed polynomial constants, no randomness.
"""

import sys
from math import gcd, isqrt, prod
from os import listdir


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            start = i * i
            sieve[start:limit + 1:i] = bytes((limit - start) // i + 1)
    return [i for i, v in enumerate(sieve) if v]


PRIMES = _primes_upto(1000)
PRIMORIAL = prod(PRIMES)
# A leftover with no prime factor <= 1000 and value below 1009**2 is prime.
SMALL_PRIME_LIMIT = 1009 * 1009

_cache = {}


def is_prime(n):
    """Primality of n, given n > 1 and gcd(n, PRIMORIAL) == 1."""
    if n < SMALL_PRIME_LIMIT:
        return True
    if n < 4294967296:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """A nontrivial divisor of composite n (coprime to the primorial)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            if r >= 8:
                # r is a power of two, so it divides evenly by 8; the
                # unrolled body saves the loop overhead on the long
                # advance phases that dominate hard semiprimes.
                for _ in range(r >> 3):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            else:
                for _ in range(r):
                    y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                m = r - k
                if m > 64:
                    m = 64
                if m == 64:
                    for _ in range(8):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in range(m):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += m
            r <<= 1
        if g == n:
            # Both factors turned up inside one batch; replay that batch
            # step by step to isolate a single one.
            g = 1
            for _ in range(64):
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g != 1:
                    break
        if g != n and g != 1:
            return g
        c += 1


def factor_rest(n, out):
    """Append the prime factors of n (coprime to PRIMORIAL) to out."""
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        sub = []
        factor_rest(root, sub)
        out.extend(sub)
        out.extend(sub)
        return
    d = rho(n)
    factor_rest(d, out)
    factor_rest(n // d, out)


def factor(x):
    cached = _cache.get(x)
    if cached is not None:
        return cached
    g = gcd(x, PRIMORIAL)
    out = []
    if g == 1:
        factor_rest(x, out)
    else:
        r = x
        gg = g
        for p in PRIMES:
            if gg == 1:
                break
            if p * p > gg:
                # gg itself is prime (its factors are all >= p).
                while r % gg == 0:
                    r //= gg
                    out.append(gg)
                gg = 1
                break
            if gg % p == 0:
                gg //= p
                while r % p == 0:
                    r //= p
                    out.append(p)
        if r > 1:
            factor_rest(r, out)
    out.sort()
    _cache[x] = out
    return out


def solve():
    try:
        names = listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    lines = [" ".join(map(str, factor(x))) for x in nums[1:1 + count]]
    text = "\n".join(lines) + "\n" if lines else ""
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    solve()
