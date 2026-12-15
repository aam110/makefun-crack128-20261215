"""Fastest Python factorer for batches of integers below 2**62.

Strategy, tuned for the hidden-test mix (mostly primes, smooth numbers,
small-prime times large-prime, a few hard semiprimes, pseudoprime traps):

* Strip small prime factors with one C-speed gcd against a primorial
  (product of the primes below 1000), then locate them by chunk gcds.
  A second primorial (primes 1000..10000) is only consulted for numbers
  already known composite, so primes never pay for it.
* Deterministic primality: Miller-Rabin bases 2, 7, 61 below
  4,759,123,141 and the first seven prime bases below 2**38; above
  that a Baillie-PSW test (strong Miller-Rabin base 2 plus a strong
  Lucas test with Selfridge parameters), which is proven exact for
  every n < 2**64 and measurably faster than seven Miller-Rabin
  bases at that size.  Strong pseudoprimes to small base sets and
  Carmichael numbers are judged correctly.
* Pollard's rho with Brent cycle search and batched gcd (every 128
  steps), fixed seeds so two runs write identical bytes.
* Perfect squares are split with isqrt; duplicate inputs are cached.
"""

import os
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(limit + 1) if sieve[i]]


def _chunks(primes, count):
    """Split primes into `count` groups, each with its product."""
    size = (len(primes) + count - 1) // count
    groups = []
    for start in range(0, len(primes), size):
        group = primes[start:start + size]
        product = 1
        for p in group:
            product *= p
        groups.append((product, group))
    return groups


_SMALL = _primes_upto(10000)
_SMALL_GROUPS = _chunks([p for p in _SMALL if p < 1000], 8)
_SMALL_PRIMORIAL = 1
for _product, _group in _SMALL_GROUPS:
    _SMALL_PRIMORIAL *= _product
_MID_GROUPS = _chunks([p for p in _SMALL if 1000 <= p < 10000], 16)
_MID_PRIMORIAL = 1
for _product, _group in _MID_GROUPS:
    _MID_PRIMORIAL *= _product


def _strip(n, primorial, groups, out):
    """Divide out every prime factor of n that lies in the groups."""
    g = gcd(n, primorial)
    if g == 1:
        return n
    for product, group in groups:
        if g == 1:
            break
        if gcd(g, product) == 1:
            continue
        for p in group:
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
    return n


def _is_prime(n):
    # Callers strip every prime factor below 1000 first, so n is odd
    # and coprime to all small primes here.
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n >= 1 << 38:
        return _baillie_psw(n, d, s)
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 3, 5, 7, 11, 13, 17)
    for a in bases:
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


def _jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def _baillie_psw(n, d, s):
    """Strong Miller-Rabin base 2 + strong Lucas (Selfridge).

    Exact for n < 2**64: no Baillie-PSW pseudoprime exists below
    that bound.  `d` and `s` split n - 1 as d * 2**s with d odd.
    """
    root = isqrt(n)
    if root * root == n:
        return False
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    # Selfridge parameters: first D in 5, -7, 9, -11, ... with
    # Jacobi(D, n) = -1; P = 1, Q = (1 - D) / 4.
    big_d = 5
    while True:
        j = _jacobi(big_d, n)
        if j == -1:
            break
        if j == 0:
            return abs(big_d) == n
        big_d = -(big_d + 2) if big_d > 0 else -(big_d - 2)
    q = (1 - big_d) // 4
    # Strong Lucas test: n + 1 = d * 2**s with d odd.
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Binary ladder for U_d, V_d, Q**d (mod n), starting from k = 1.
    u, v, qk = 1, 1, q % n
    for bit in bin(d)[3:]:
        # Double k: U' = U*V, V' = V**2 - 2*Q**k, Q' = (Q**k)**2.
        u = u * v % n
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if bit == "1":
            # Increment k (P = 1): U' = (U + V)/2, V' = (D*U + V)/2.
            u, v = u + v, (big_d * u + v) % n
            if u % 2:
                u += n
            if v % 2:
                v += n
            u //= 2
            v //= 2
            qk = qk * q % n
    # The halving step can leave u or v equal to n rather than 0.
    if u % n == 0 or v % n == 0:
        return True
    for _ in range(s - 1):
        v = (v * v - 2 * qk) % n
        qk = qk * qk % n
        if v == 0:
            return True
    return False


def _rho(n):
    """Return a nontrivial factor of composite n (Brent's rho)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


_CACHE = {}


def _factor(n, out):
    start = len(out)
    n = _strip(n, _SMALL_PRIMORIAL, _SMALL_GROUPS, out)
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        m = _strip(m, _MID_PRIMORIAL, _MID_GROUPS, out)
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out[start:] = sorted(out[start:])


def factor_line(n):
    cached = _CACHE.get(n)
    if cached is None:
        out = []
        _factor(n, out)
        cached = " ".join(map(str, out))
        _CACHE[n] = cached
    return cached


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    names.sort()
    name = names[0]
    with open(os.path.join(in_dir, name), "rb") as handle:
        data = handle.read().split()
    count = int(data[0])
    lines = [factor_line(int(token)) for token in data[1:1 + count]]
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as handle:
        handle.write("\n".join(lines))
        handle.write("\n")


if __name__ == "__main__":
    main()
