"""Crack 128 big numbers: factor up to 128 integers below 2^62 into primes, least CPU wins.

Reads /input/<id>.in (line 1 = N, then N lines of one X) and writes /output/<id>.out,
line i = the prime factors of the i-th X in non-decreasing order, space separated.

Cheapest test first, so nothing expensive runs that a cheaper proof could have settled:
  * fast trial division by primes <= 50 (catches most small factors)
  * one gcd with primorial of primes 53..2000 strips remaining small factors at once
  * a leftover below 2000^2 with no factor below 2000 is prime by exhaustion (no Miller-Rabin)
  * perfect squares, cubes, 4th powers split by integer roots, never by rho
  * otherwise deterministic 7-base Miller-Rabin (exact for every n < 2^64), then Brent's
    cycle-finding rho with (x-y) product batched, one modulo per 4 steps
Everything is deterministic: fixed polynomial constants, no randomness anywhere.
"""
import os
from math import gcd, isqrt

IN_DIR = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
OUT_DIR = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'

# Primes <= 50: explicit trial division (15 primes, catches ~90% of small factors fastest)
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)

# Primes 53..2000: one gcd with their primorial strips the rest in C speed
PRIMES = (
    53, 59, 61, 67, 71, 73, 79, 83, 89,
    97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
    157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281,
    283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
    367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
    439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503,
    509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593,
    599, 601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659,
    661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827,
    829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911,
    919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
    1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069,
    1087, 1091, 1093, 1097, 1103, 1109, 1117, 1123, 1129, 1151, 1153, 1163,
    1171, 1181, 1187, 1193, 1201, 1213, 1217, 1223, 1229, 1231, 1237, 1249,
    1259, 1277, 1279, 1283, 1289, 1291, 1297, 1301, 1303, 1307, 1319, 1321,
    1327, 1361, 1367, 1373, 1381, 1399, 1409, 1423, 1427, 1429, 1433, 1439,
    1447, 1451, 1453, 1459, 1471, 1481, 1483, 1487, 1489, 1493, 1499, 1511,
    1523, 1531, 1543, 1549, 1553, 1559, 1567, 1571, 1579, 1583, 1597, 1601,
    1607, 1609, 1613, 1619, 1621, 1627, 1637, 1657, 1663, 1667, 1669, 1693,
    1697, 1699, 1709, 1721, 1723, 1733, 1741, 1747, 1753, 1759, 1777, 1783,
    1787, 1789, 1801, 1811, 1823, 1831, 1847, 1861, 1867, 1871, 1873, 1877,
    1879, 1889, 1901, 1907, 1913, 1931, 1933, 1949, 1951, 1973, 1979, 1987,
    1993, 1997, 1999,
)
PP = 0xb56eb71a9ef9deadb240a3de882c2bb4f1f9c7f7a0dcb978d2f4aee861821c1b7ec6e21613674846d5f056accf369f74fc94a986fd19c95a20ab8a8a4c181564d2eacf6bca69eee6a8ccf8d31573aba1465df70cab1b39052ec3d49203c918c8205b025d49571db031b8740349d973608d180663e64aedc0465d78107aabcc6d54a3145c09a183690d2c3f81e9584fbb947a8894364a177d379cd5e67cb0735860f2b335203235f67159e64400306d425ac46b8502c24ef46b5b66d29166e687bc1988794be9f3d3d47592fea8b2964d6ec9b4630c3f39d1a2ba07f149547dfe39cd0cf21176f557dc9776d6a9cf825dff4bf7a648147a6fa25670618db860d54b9f569b20e4481c83271cee9033920af9ae90109994d4ef8b07d820c292c4ed8ec106c5cec88cc43f693b23a9b320e16a7f11de54a951981f10e82d6794763ad9e91229344f82439cf60f8fae4b07fdfd197233eb27f

BB = 4000000  # 2000 squared: no prime factor below 2000 + below this => prime
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
BASES_SMALL = (2, 3, 5, 7, 11, 13)


def is_prime(n):
    """Deterministic Miller-Rabin: exact for every n below 2^64."""
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    for a in (BASES_SMALL if n < 3474749660383 else BASES):
        a %= n
        if a < 2:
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


def brent(n):
    """A non-trivial factor of the odd composite n with no factor below 2000."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = 2
        x = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if 128 < r - k else r - k
                for _ in range(lim >> 2):
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    y = (y * y + c) % n; q = q * (x - y)
                    q %= n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y)
                g = gcd(q % n, n)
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


def _iroot(n, k):
    """Integer k-th root: largest r such that r**k <= n. Binary search, no floats."""
    if n < 2:
        return n
    # Initial hi bound via bit length: 2^(ceil(bitlen/k)) >= n^(1/k)
    hi = 1 << ((n.bit_length() + k - 1) // k)
    lo = 1
    while lo <= hi:
        mid = (lo + hi) >> 1
        p = mid ** k
        if p == n:
            return mid
        if p < n:
            lo = mid + 1
        else:
            hi = mid - 1
    return hi


def _split(n, res):
    """Factor n (no prime factor below 2000) into res, ascending parts unordered."""
    stack = [n]
    push = stack.append
    pop = stack.pop
    while stack:
        m = pop()
        if m < BB or is_prime(m):
            res.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            push(r)
            push(r)
            continue
        r = _iroot(m, 3)
        if r * r * r == m:
            push(r)
            push(r)
            push(r)
            continue
        r = _iroot(m, 4)
        if r * r * r * r == m:
            push(r)
            push(r)
            push(r)
            push(r)
            continue
        d = brent(m)
        push(d)
        push(m // d)


def factor(x):
    """The answer line for x: its primes in non-decreasing order, space separated."""
    res = []
    # Fast explicit trial division for smallest primes (most common factors)
    for p in SMALL_PRIMES:
        while x % p == 0:
            res.append(p)
            x //= p
    # One gcd with primorial of primes 53..2000 gets the rest of small factors
    g = gcd(x, PP)
    if g != 1:
        for p in PRIMES:
            if g % p == 0:
                g //= p
                while x % p == 0:
                    res.append(p)
                    x //= p
                if g == 1:
                    break
    if x > 1:
        if x < BB:
            res.append(x)
        else:
            _split(x, res)
            res.sort()
    return ' '.join(map(str, res))


def main():
    name = os.listdir(IN_DIR)[0]
    with open(os.path.join(IN_DIR, name), 'rb') as f:
        data = f.read().split()
    n = int(data[0])
    seen = {}
    lines = []
    for i in range(1, n + 1):
        x = int(data[i])
        line = seen.get(x)
        if line is None:
            line = factor(x)
            seen[x] = line
        lines.append(line)
    with open(os.path.join(OUT_DIR, (name[:-3] if name[-3:] == '.in' else name) + '.out'), 'w') as f:
        f.write('\n'.join(lines))
        f.write('\n')


main()