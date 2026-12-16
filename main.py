import os
from math import gcd, isqrt

# primes below 1000 by a tiny sieve, grouped into primorial chunks whose
# product stays under ~2^62 so one gcd per chunk strips many small factors
def _primes(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit:i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]

PRIMES = _primes(1000)
CHUNKS = []
_cur = 1
_grp = []
for _p in PRIMES:
    if _cur * _p > (1 << 62):
        CHUNKS.append((_cur, _grp))
        _cur = 1
        _grp = []
    _cur *= _p
    _grp.append(_p)
if _grp:
    CHUNKS.append((_cur, _grp))

# deterministic Miller-Rabin base sets by size
def is_prime(n):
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
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13, 17)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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

# Brent's variant of Pollard rho with batched gcd; deterministic seeds
def _rho(n):
    if n % 2 == 0:
        return 2
    seed = 0x9E3779B97F4A7C15 ^ n
    while True:
        seed = (seed * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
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
        # unlucky polynomial: loop with the next seed

def _factor_into(n, out):
    # n > 1, no prime factor below 1000
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        _factor_into(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = _rho(n)
    _factor_into(d, out)
    _factor_into(n // d, out)

_cache = {}

def sigma(n):
    hit = _cache.get(n)
    if hit is not None:
        return hit
    m = n
    fac = {}
    for prod, grp in CHUNKS:
        if m == 1:
            break
        if grp[0] * grp[0] > m:
            # every smaller prime already tested: m itself is prime
            fac[m] = fac.get(m, 0) + 1
            m = 1
            break
        if gcd(m, prod) == 1:
            continue
        for p in grp:
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                fac[p] = e
                if m == 1:
                    break
    if m > 1:
        _factor_into(m, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _cache[n] = total
    return total

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    answers = [str(sigma(int(tok))) for tok in data[1:1 + count]]
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")

if __name__ == "__main__":
    main()
