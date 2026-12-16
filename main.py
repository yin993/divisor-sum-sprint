import os
from math import gcd, isqrt

# Primorials of the primes up to 47 and 53..97: one C-level gcd each
# strips (or rules out) all small factors far faster than trial division.
_P1 = 614889782588491410  # product of primes <= 47
_P2 = 3749562977351496827  # product of primes 53..97
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    # Small factors are already stripped by the primorial gcds in sigma();
    # the Sinclair bases below are deterministic for all n < 2^64 anyway.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def pollard(n):
    if n % 2 == 0:
        return 2
    # Deterministic pseudo-random starts/c derived from n; vary on failure
    # (x^2+1 from 2 is known to stall on some inputs).
    seed = n ^ 0x9E3779B97F4A7C15
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        y = seed % n
        c = (seed >> 17) % (n - 1) + 1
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
                for _ in range(min(m, r - k)):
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


def sigma(n):
    factors = {}
    # Strip small factors via primorial gcds.
    if gcd(n, _P1) > 1 or gcd(n, _P2) > 1:
        for p in _SMALL:
            if p * p > n:
                break
            while n % p == 0:
                n //= p
                factors[p] = factors.get(p, 0) + 1
            if n == 1:
                break
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = pollard(m)
        stack.append(d)
        stack.append(m // d)
    result = 1
    for p, e in factors.items():
        s = 1
        pw = 1
        for _ in range(e):
            pw *= p
            s += pw
        result *= s
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    out = []
    for x in nums[1:1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
