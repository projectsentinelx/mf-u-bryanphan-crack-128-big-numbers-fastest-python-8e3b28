"""Crack 128 big numbers: factor up to 128 integers below 2^62 into primes, least CPU wins.

Reads /input/<id>.in (line 1 = N, then N lines of one X) and writes /output/<id>.out,
line i = the prime factors of the i-th X in non-decreasing order, space separated.

Cheapest test first, so nothing expensive runs that a cheaper proof could have settled:
  * one gcd with the primorial of every prime below 4096 strips all small factors at once
  * a leftover below 4096^2 with no factor below 4096 is prime by exhaustion (no Miller-Rabin)
  * perfect squares and cubes split by integer roots, never by rho
  * otherwise deterministic 7-base Miller-Rabin (exact for every n < 2^64), then Brent's
    cycle-finding rho with the (x-y) product batched and only one modulo per 4 steps
Everything is deterministic: fixed polynomial constants, no randomness anywhere.
"""
import os
from math import gcd, isqrt

IN_DIR = os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
OUT_DIR = os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'

# Every prime below 4096, and their product. All factors below 4096 come out in one gcd.
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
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
    1993, 1997, 1999, 2003, 2011, 2017, 2027, 2029, 2039, 2053, 2063, 2069,
    2081, 2083, 2087, 2089, 2099, 2111, 2113, 2129, 2131, 2137, 2141, 2143,
    2153, 2161, 2179, 2203, 2207, 2213, 2221, 2237, 2239, 2243, 2251, 2267,
    2269, 2273, 2281, 2287, 2293, 2297, 2309, 2311, 2333, 2339, 2341, 2347,
    2351, 2357, 2371, 2377, 2381, 2383, 2389, 2393, 2399, 2411, 2417, 2423,
    2437, 2441, 2447, 2459, 2467, 2473, 2477, 2503, 2521, 2531, 2539, 2543,
    2549, 2551, 2557, 2579, 2591, 2593, 2609, 2617, 2621, 2633, 2647, 2657,
    2659, 2663, 2671, 2677, 2683, 2687, 2689, 2693, 2699, 2707, 2711, 2713,
    2719, 2729, 2731, 2741, 2749, 2753, 2767, 2777, 2789, 2791, 2797, 2801,
    2803, 2819, 2833, 2837, 2843, 2851, 2857, 2861, 2879, 2887, 2897, 2903,
    2909, 2917, 2927, 2939, 2953, 2957, 2963, 2969, 2971, 2999, 3001, 3011,
    3019, 3023, 3037, 3041, 3049, 3061, 3067, 3079, 3083, 3089, 3109, 3119,
    3121, 3137, 3163, 3167, 3169, 3181, 3187, 3191, 3203, 3209, 3217, 3221,
    3229, 3251, 3253, 3257, 3259, 3271, 3299, 3301, 3307, 3313, 3319, 3323,
    3329, 3331, 3343, 3347, 3359, 3361, 3371, 3373, 3389, 3391, 3407, 3413,
    3433, 3449, 3457, 3461, 3463, 3467, 3469, 3491, 3499, 3511, 3517, 3527,
    3529, 3533, 3539, 3541, 3547, 3557, 3559, 3571, 3581, 3583, 3593, 3607,
    3613, 3617, 3623, 3631, 3637, 3643, 3659, 3671, 3673, 3677, 3691, 3697,
    3701, 3709, 3719, 3727, 3733, 3739, 3761, 3767, 3769, 3779, 3793, 3797,
    3803, 3821, 3823, 3833, 3847, 3851, 3853, 3863, 3877, 3881, 3889, 3907,
    3911, 3917, 3919, 3923, 3929, 3931, 3943, 3947, 3967, 3989, 4001, 4003,
    4007, 4013, 4019, 4021, 4027, 4049, 4051, 4057, 4073, 4079, 4091, 4093,
)
PP = 0x4fe43c99ab1d4b82fb62181608cdf254da35e2509ca1ed2c61a2bc632b4ab01e7665bdc31494e92728925dd7211e8f94b33cf972e2da39b982cb3198b48b74f444d48c40a4286b87bea0b342dd5b00cfd3fe713196fe1a8ef91bfdb256567e83d0f5e4ef8f6f9ff93a21acff3cb617353bc083f1ab635e8507d26ee4308e43ea5d24dde0b1c0b54c1ae384925f2bc1b4283dd5a1d6818e43ed2055fb92d7615f7aeeeb20453336aede273f9dbc43147355bed9561b3167d47f61365a5992721e1c3cd5e6b1b79446b05bc870771d736d4107df5b51059b9a3bff8319130832b54f6820037de9ea7b9cf653b6d1c0d9a37e82d299f2b2116364710c914889f6c5c434731116567cef6d762085c1ce7e7f208db9f843b93d4478594a76af1793d223c27d0702cd452d627568648bad61b1ef7ec587d8ee97c3ad83eef04dd264c0ea1dad1adea22ae802a68734da7e4a1312de6e133630b46620919769a561060cc0caedfd396a9ade2550c1603d29840d68d64c2926fe0d7d245f1819f8ec09ed98e718eb0c68415bd6dbcceb2ae3a354611db9601f72512100a679c9baadc7e2ef50684dae00f67df611174a37f0e0d4ab9828a78c8e5d7a07fd94fd92813231964f0475240b9a774bf08d679d0ff0f27ba0923366a8e3d56f04134f2f87b6acb0e79f4806136de2f7443a0a3d2f3a4716ec861f62dcfc63f58a181987d26ec1c05015a9223b822688cd18e8934197b55f94bd3fbbf956d93c74cb54193fa4235492be0371bac7c60c03b2d3ab16fac739a8b664739ac4334684779568f7ba8358664e5012ef9447d20db63182edebe75ec48aa62444146a198b25836d74d954225debb8bde3fd1fc702db92d856c497cf39a316cdb72d61f205a8eeffbbf4e1c08e4fdc500a6931ff93603bdb5302749b6faa6674a337c963c027a1af07146ea2a7db8fb555d5fc9a6c63def4697757c11e623c79733d1a9e1ed585af2fe3667580230c2bfdb9bb81938dbf0a7cbf93ef619c08baa76

BB = 16777216  # 4096 squared: no prime factor below 4096 + below this => prime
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
    """A non-trivial factor of the odd composite n with no factor below 4096."""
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


def _isqrt(n):
    """Integer square root using math.isqrt (Python 3.8+)."""
    return isqrt(n)


def _iroot(n, k):
    """Integer k-th root: largest r such that r**k <= n. Binary search, no floats."""
    if n < 2:
        return n
    lo, hi = 1, int(n ** (1.0 / k)) + 2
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
    """Factor n (no prime factor below 4096) into res, ascending parts unordered."""
    stack = [n]
    push = stack.append
    pop = stack.pop
    while stack:
        m = pop()
        if m < BB or is_prime(m):
            res.append(m)
            continue
        r = _isqrt(m)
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
