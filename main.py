"""Factor each of up to 128 integers (2 <= X <= 2^62 - 1) into primes, fastest wins.

Reads /input/<id>.in  (line 1 = N, then N lines of one X each)
Writes /output/<id>.out (line i = the prime factors of the i-th X, non-decreasing, space separated)

Pure standard library, no network, deterministic (no randomness anywhere).
"""
import os
import sys
from math import gcd, isqrt

IN_DIR = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
OUT_DIR = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'

# Primes below 1000: trial division strips the cheap factors before rho.
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
         71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
         151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
         233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
         317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
         419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
         503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
         607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
         701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
         811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
         911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for every n below 2^64 (the 7-base set)."""
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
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


def brent(n):
    """One non-trivial factor of the odd composite n (Brent's cycle search)."""
    if not n & 3:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if 128 < r - k else r - k
                for _ in range(lim):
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


def factor(n, out):
    """Append the prime factors of n to out, ascending."""
    for p in SMALL:
        if n % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                return
    if n > 1:
        _split(n, out)
    return


def _split(n, out):
    """Factor n (no factor below 1000) into out, ascending."""
    stack = [n]
    while stack:
        m = stack.pop()
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        d = brent(m)
        stack.append(d)
        stack.append(m // d)
    return


def main():
    name = os.listdir(IN_DIR)[0]
    with open(os.path.join(IN_DIR, name), 'rb') as f:
        data = f.read().split()
    n = int(data[0])
    res = []
    for i in range(1, n + 1):
        out = []
        factor(int(data[i]), out)
        out.sort()
        res.append(' '.join(map(str, out)))
    stem = name[:-3] if name.endswith('.in') else name
    with open(os.path.join(OUT_DIR, stem + '.out'), 'w') as f:
        f.write('\n'.join(res))
        f.write('\n')


main()
