"""Sum of all positive divisors (sigma) for up to 128 integers below 2^62.

Reads the single input file in $MAKEFUN_INPUT_DIR (or /input): line 1 is
N, then N integers X.  Writes one sigma(X) per line to the matching .out
file in $MAKEFUN_OUTPUT_DIR (or /output).

Method per number: strip small prime factors by trial division, test the
remainder with a deterministic Miller-Rabin for 64-bit integers, and split
anything still composite with Brent's variant of Pollard's rho using
batched gcds.  Sigma is then the product over prime powers p^e of
(p^(e+1) - 1) / (p - 1).  Standard library only, no randomness: every
run writes identical bytes.
"""

import os
from math import gcd, isqrt


def small_primes(limit=1000):
    """All primes below limit, by a plain sieve."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, is_p in enumerate(sieve) if is_p]


SMALL = small_primes()

# Deterministic Miller-Rabin bases for every integer below 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Exact primality for n < 2^64 (deterministic Miller-Rabin)."""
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
    for a in MR_BASES:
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


def pollard_brent(n):
    """A nontrivial factor of composite n (Brent's Pollard rho).

    Deterministic: the polynomial x^2 + c starts at c = 1 and c grows by
    one whenever a cycle closes without splitting n, so numbers that
    defeat one constant are retried with the next.  Differences are
    multiplied together and one gcd is taken per batch of 128 steps.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            steps = r
            while steps:
                y = (y * y + c) % n
                steps -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                while steps:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    steps -= 1
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            # The batch caught both factors at once; replay it step by
            # step to isolate one of them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor_into(n, counts):
    """Add the prime factorization of n into the dict counts."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        # A perfect square (prime square, square of a product, fourth
        # power, ...): factor the root twice instead of running rho.
        factor_into(root, counts)
        factor_into(root, counts)
        return
    d = pollard_brent(n)
    factor_into(d, counts)
    factor_into(n // d, counts)


def sigma(x):
    """Sum of all positive divisors of x, 1 and x included."""
    counts = {}
    m = x
    for p in SMALL:
        if p * p > m:
            break
        while m % p == 0:
            counts[p] = counts.get(p, 0) + 1
            m //= p
    if m > 1:
        factor_into(m, counts)
    total = 1
    for p, e in counts.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    numbers = [int(tok) for tok in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for x in numbers:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
