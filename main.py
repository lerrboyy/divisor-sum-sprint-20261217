"""Divisor Sum Sprint: exact sigma(X) for X < 2^62, as fast as Python allows.

Strategy (see design notes): one primorial gcd strips small factors,
size-tiered deterministic Miller-Rabin proves primes, perfect square /
cube shortcuts bypass Pollard rho where they apply, and Pollard-Brent
with batched gcd splits what is left. No randomness anywhere.
"""

import os
from math import gcd, isqrt

# Primes up to 47 and their product (58 bits). One gcd against the
# product reveals whether any of them divides X.
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
_PRIMORIAL = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62, n odd, no factor <= 47.

    Fewest proven bases for the size: 2,7,61 below 2^32; the first five
    primes below 2152302898747; the 7-base set that decides < 2^64 above
    that, with base 2 first for cheap composite rejection.
    """
    if n < 2809:  # 53^2: any composite would have shown a factor <= 47
        return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4294967296:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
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


def _pollard(n):
    """Return a nontrivial factor of composite n (no factor <= 47).

    Brent's cycle search on x^2 + c, differences batched into one
    product with a gcd per batch. Benchmarked tuning: the batch grows
    from 128 to 512 once the search radius is large (hard semiprimes
    dominate CPU, and a wide batch amortises gcd there, while a narrow
    one avoids overshooting a small factor's collision), and inside a
    batch the product is reduced mod n only every 16 steps -- letting
    it grow to ~1000 bits in C is cheaper than a Python-level mod per
    step. Deterministic ladder c = 1, 2, 3, ... covers inputs where
    one constant closes without a factor; a batch whose gcd collapses
    to n is replayed step by step.
    """
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            batch = 512 if r >= 16384 else 128
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                take = r - k
                if take > batch:
                    take = batch
                done = 0
                while done < take:
                    step = take - done
                    if step > 16:
                        step = 16
                    for _ in range(step):
                        y = (y * y + c) % n
                        q *= x - y
                    q %= n
                    if q == 0:
                        break
                    done += step
                g = gcd(q, n)
                k += take
            r <<= 1
        if g == n:
            # Replay the final batch one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _sigma(x):
    """Sum of all positive divisors of x, exact."""
    counts = {}
    n = x
    if gcd(n, _PRIMORIAL) != 1:
        for p in _SMALL:
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = e
                if n == 1:
                    break
    if n == 1:
        stack = []
    elif not counts and _is_prime(n):
        return x + 1  # x itself is prime: the common fast path
    else:
        stack = [(n, 1)]
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        t = isqrt(m)
        if t * t == m:
            stack.append((t, mult * 2))
            continue
        if _is_prime(m):
            counts[m] = counts.get(m, 0) + mult
            continue
        # Cube shortcut (only where Pollard would walk far): float
        # only seeds, exact cubes decide.
        if m > 1000000000:
            t = round(m ** (1.0 / 3.0))
            while t * t * t < m:
                t += 1
            while t * t * t > m:
                t -= 1
            if t * t * t == m:
                stack.append((t, mult * 3))
                continue
        d = _pollard(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    result = 1
    for p, e in counts.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    count = int(data[0])
    cache = {}
    out = []
    append = out.append
    for token in data[1:count + 1]:
        x = int(token)
        v = cache.get(x)
        if v is None:
            v = _sigma(x)
            cache[x] = v
        append(str(v))
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(out))
        f.write("\n")


if __name__ == "__main__":
    main()
