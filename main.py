# Sigma for up to 128 integers below 2^62, inside a 0.75s cap.
# Strategy: strip small factors by trial division with every prime
# below 1000, decide primality with the seven Miller-Rabin bases
# proven for all numbers under 2^64, and split what is left with
# Pollard's rho in Brent's form. The batch gcd runs every 128 steps;
# if a cycle closes without a factor, the constant changes and the
# search restarts, which the restart-heavy tests demand. Sigma is
# then the product over prime powers of (p^(e+1)-1)/(p-1), kept in
# Python integers so sums past 2^64 stay exact.

import os
from math import gcd

SMALL = []
_sieve = bytearray(b"\x01") * 1000
for _i in range(2, 1000):
    if _sieve[_i]:
        SMALL.append(_i)
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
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
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    parts = []
    for p in SMALL:
        if p * p > x:
            break
        while x % p == 0:
            parts.append(p)
            x //= p
    if x > 1:
        factor(x, parts)
    parts.sort()
    total = 1
    i = 0
    while i < len(parts):
        j = i
        while j < len(parts) and parts[j] == parts[i]:
            j += 1
        p = parts[i]
        total *= (pow(p, j - i + 1) - 1) // (p - 1)
        i = j
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = [int(t) for t in fh.read().split()]
    cache = {}
    answers = []
    for x in nums[1 : 1 + nums[0]]:
        if x not in cache:
            cache[x] = str(sigma(x))
        answers.append(cache[x])
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
