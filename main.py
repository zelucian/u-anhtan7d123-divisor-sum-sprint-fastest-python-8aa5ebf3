#!/usr/bin/env python3
"""sigma(X) for up to 128 integers X < 2^62, as fast as pure Python allows.

Pipeline per X:
  1. Batch-gcd against the primorial of the primes <= 1000 strips every
     small prime factor (with multiplicity) in one C-level gcd.
  2. Perfect square / cube roots are peeled off with math.isqrt / a float
     cube-root seed (prime squares near 2^62 would otherwise force rho to
     hunt a ~2^31 factor).
  3. Deterministic Miller-Rabin for < 2^64 (the known 7-base set) via the
     C implementation of three-argument pow() recognises primes.
  4. Remaining hard composites go through, in order: a short Fermat
     difference-of-squares scan (catches close prime pairs), a capped
     Pollard-Brent rho run (catches any modest factor), Pollard's p-1
     stage 1 with B = 5000 -- one C-level pow() per exponent chunk,
     which splits roughly a third of balanced semiprimes for a few
     percent of rho's cost -- and finally the resumed rho run.
sigma is then assembled multiplicatively from the factorisation.
"""
import os
from math import gcd, isqrt, prod

# Primes up to 1000 (sieve at import: 1000 bytes, negligible).
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
SMALL_PRIMES = [i for i in range(1001) if _sieve[i]]
PRIMORIAL = prod(SMALL_PRIMES)  # ~1380 bits; gcd(x, PRIMORIAL) is C-speed
del _sieve, _i

# Deterministic Miller-Rabin bases for n < 2^64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64.  Assumes n odd, n > 2,
    and no prime factor <= 1000 (guaranteed by the primorial strip)."""
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    for a in _MR_BASES:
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


def _rho_rounds(n, c, y, r, r_limit):
    """Pollard-Brent rounds with block sizes r, 2r, ... while r <= r_limit
    (r_limit None = run to completion).  Returns (factor, y, r): factor
    is a nontrivial divisor, or None if the cap was hit, in which case
    (y, r) is the resumable state; factor == n signals a degenerate
    polynomial that the caller should retry with another constant."""
    g = 1
    x = ys = 0
    while g == 1:
        if r_limit is not None and r > r_limit:
            return None, y, r
        x = y
        # Advance the anchor by r steps (unrolled by 4; r is a power of 2).
        left = r
        while left >= 4:
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            left -= 4
        while left:
            y = (y * y + c) % n
            left -= 1
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            lim = r - k
            if lim > 128:
                lim = 128
            left = lim
            while left >= 4:
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                y = (y * y + c) % n
                q = q * (x - y) % n
                left -= 4
            while left:
                y = (y * y + c) % n
                q = q * (x - y) % n
                left -= 1
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        # Backtrack one step at a time from the last block start.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
    return g, y, r


_P_MINUS_1_CHUNKS = None


def _p_minus_1(n):
    """Pollard p-1 stage 1, B = 5000.  The exponent (product of prime
    powers <= 5000, ~7200 bits) is split into 8 chunks so a factor is
    caught as soon as one prime's p-1 divides the partial exponent,
    instead of collapsing to gcd == n.  Each chunk is one C-level
    pow().  Returns a nontrivial factor or None."""
    global _P_MINUS_1_CHUNKS
    if _P_MINUS_1_CHUNKS is None:
        bound = 5000
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 71):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
        powers = []
        for p in range(2, bound + 1):
            if sieve[p]:
                q = p
                while q * p <= bound:
                    q *= p
                powers.append(q)
        chunks = []
        per = (len(powers) + 7) // 8
        for i in range(0, len(powers), per):
            chunks.append(prod(powers[i : i + per]))
        _P_MINUS_1_CHUNKS = chunks
    a = 2
    for chunk in _P_MINUS_1_CHUNKS:
        a = pow(a, chunk, n)
        g = gcd(a - 1, n)
        if g == n:
            return None  # both factors smooth at once; let rho finish
        if g > 1:
            return g
    return None


def rho(n):
    """One nontrivial factor of composite n (no small factors, not a
    perfect power, not prime)."""
    # Fermat scan: 512 steps catch prime pairs within ~3e6 of each
    # other near 2^31, for well under 1% of a full rho run.
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(512):
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b
        b2 += 2 * a + 1
        a += 1
    c = 1
    while True:
        # Capped rho first: cheap factors never pay for the p-1 stage.
        g, y, r = _rho_rounds(n, c, 2, 1, 1024)
        if g is None:
            g = _p_minus_1(n)
            if g is not None:
                return g
            g, y, r = _rho_rounds(n, c, y, r, None)
        if g != n:
            return g
        c += 1  # degenerate polynomial for this n; try the next one


def sigma(x):
    """Sum of all positive divisors of x (x >= 1)."""
    if x == 1:
        return 1
    factors = {}  # prime -> exponent

    # 1. Strip small prime factors via one primorial gcd.
    g = gcd(x, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if g % p == 0:
                e = 0
                while x % p == 0:
                    x //= p
                    e += 1
                factors[p] = e
                g //= p
                if g == 1:
                    break
        if x == 1:
            return _sigma_from(factors)

    # 2-4. Split the remainder (no prime factor <= 1000) with a stack.
    stack = [x]
    prime_cache = {}
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        # Cube check: float seed is within a couple of units at 2^62.
        t = round(m ** (1.0 / 3.0))
        for cand in (t - 1, t, t + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.extend((cand, cand, cand))
                break
        else:
            prime = prime_cache.get(m)
            if prime is None:
                prime = prime_cache[m] = is_prime(m)
            if prime:
                factors[m] = factors.get(m, 0) + 1
            else:
                d = rho(m)
                stack.append(d)
                stack.append(m // d)
    return _sigma_from(factors)


def _sigma_from(factors):
    result = 1
    for p, e in factors.items():
        # 1 + p + ... + p^e, built iteratively (e is usually tiny).
        term = 1
        power = 1
        for _ in range(e):
            power *= p
            term += power
        result *= term
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data]
    values = numbers[1 : 1 + numbers[0]] if numbers else []
    cache = {}
    out_lines = []
    for x in values:
        s = cache.get(x)
        if s is None:
            s = cache[x] = sigma(x)
        out_lines.append(str(s))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(out_lines))
        if out_lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
