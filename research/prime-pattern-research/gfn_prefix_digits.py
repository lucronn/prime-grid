"""Exact gcd windows, small literal-digit panels and Fourier controls."""

from cmath import exp
from collections import Counter
from itertools import combinations
from math import comb, gcd, isqrt, lcm, log, pi, prod


def run_bound(length, cutoff, count):
    """Integer form of the strict sliding-window bound."""
    slack = count*cutoff-length
    if slack <= 0:
        return length
    return count-1+(comb(count+1, 3)*(length-2*cutoff)-1)//slack


def check_prefixes(h, tally):
    digits = bin(h)[2:]
    width = len(digits)
    threshold = (17*width+59)//60
    prefix = 0
    rows = []
    for i, bit in enumerate(digits[:-1], 1):
        prefix = 2*prefix+int(bit)
        g = gcd(prefix, h)
        assert g < 1 << min(i, width-i)
        if bit == '1':
            rows.append((i, g))
        else:
            assert rows[-1][1] == g
            tally["zero_steps"] += 1
    bad = [i for i, g in rows if g >= 1 << threshold]
    tally["bad_runs"] += len(bad)
    tally["most_bad"] = max(tally["most_bad"], len(bad))
    for k in range(3, 6):
        assert len(bad) <= max(0, run_bound(width, threshold, k))
        for end in range(k, len(rows)+1):
            window = rows[end-k:end]
            factors = [g for _, g in window]
            common = 1
            gaps = 0
            for (i, g), (j, t) in combinations(window, 2):
                overlap = gcd(g, t)
                suffix = (h >> (width-j)) % (1 << (j-i))
                assert 0 < suffix < 1 << (j-i) and suffix % overlap == 0
                common *= overlap
                gaps += j-i
            assert prod(factors) <= lcm(*factors)*common < h << gaps
            tally["windows", k] += 1
    tally["inputs"] += 1


def physical():
    level = 1 << 23
    limits = []
    for shift in range(4, 11):
        width = (40-shift)*level
        threshold = (37-2*shift)*(level//2)
        limits.append(min(run_bound(width, threshold, k) for k in (3, 4, 5)))
    assert limits == [5, 7, 8, 10, 13, 18, 24]
    n = 2048
    rank = n*(n+1)-2*comb(n//2, 2)
    assert rank == 3148800 and n*(n+1) < 1 << 23
    assert 3+40*level*7//10 < 1 << 28
    room = level-369-rank-n-23-4
    margins = [room-29*(n+1)-5170000,
               room-85*(n+1)-5050000,
               room-29*(n+1)-29*178000]
    assert min(margins) > 5000
    print("Exceptional runs, margins", limits, margins)


def spectrum(values):
    p = len(values)
    roots = [exp(-2j*pi*k/p) for k in range(p)]
    return sum(abs(sum(value*roots[k*i % p] for i, value in enumerate(values)))
               for k in range(p))/p


def fourier():
    for p in (17, 41, 97, 257):
        width = p.bit_length()
        end_bits = [int(x % 2 == 1 and x >> (width-2) == 1) for x in range(p)]
        middle = [int((x >> 1) & 3 == 1) for x in range(p)]
        fractional = [exp(2j*pi*3*x/8) for x in range(p)]
        norms = list(map(spectrum, (end_bits, middle, fractional)))
        assert norms[0] < 2+log(p)
        assert norms[1] < (3+log(p))*(2+log(8))
        assert norms[2] < 3+log(p)
        if p in (17, 257):
            assert sum(x >> (width-1) for x in range(p)) == 1
        print("Fourier", p, [round(value, 5) for value in norms])


def generator(p):
    order = p-1
    primes = []
    q = 2
    while q*q <= order:
        if order % q == 0:
            primes.append(q)
            while order % q == 0:
                order //= q
        q += 1
    if order > 1:
        primes.append(order)
    return next(a for a in range(2, p) if all(pow(a, (p-1)//q, p) != 1 for q in primes))


def small_prime(d, p):
    h = d*d
    digits = bin(h)[2:]
    i = max(i for i in range(1, len(digits)//2+1)
            if digits[i-1] == '1' and gcd(int(digits[:i], 2), h) == 1)
    e = int(digits[:i], 2)
    a, b = map(int, digits[i:i+2])
    initial = pow(3, e, p)
    target = [pow(3, v, p) for v in (e, 2*e+a, 4*e+2*a+b)]
    step = pow(generator(p), 256, p)
    x = initial
    patterns = Counter()
    zeros = 0
    for index in range(h):
        y = x*x*3**a % p
        z = y*y*3**b % p
        if not index:
            assert [x, y, z] == target
        if not ((x ^ target[0]) & 1 or (y ^ target[1]) & 32 or (z ^ target[2]) & 1024):
            assert pow(x, h, p) == pow(initial, h, p)
            signs = [pow(v, (p-1)//2, p) for v in (y-x, y+x, z-x, z+x, z-y, z+y)]
            if all(signs):
                if a == b:
                    assert signs[4] == (-1)**a*signs[0]*signs[1] % p
                patterns[tuple(signs)] += 1
            else:
                zeros += 1
        x = x*step % p
    assert x == initial
    admissible = 32 if a == b else 64
    print("Panel d,p,e,word,regular,zeros,patterns,missing,min",
          d, p, e, str(a)+str(b), sum(patterns.values()), zeros,
          len(patterns), admissible-len(patterns), min(patterns.values()))


def run():
    physical()
    tally = Counter()
    for h in range(3, 8192, 2):
        check_prefixes(h, tally)
    for d in range(5, 105, 2):
        for level in (4, 8, 16):
            check_prefixes(d**(level-1), tally)
    print("Gcd controls", dict(tally))
    fourier()
    count = 0
    for d in range(101, 400, 2):
        p = (16*d)**2+1
        if d % 3 and all(p % q for q in range(3, isqrt(p)+1, 2)):
            small_prime(d, p)
            count += 1
            if count == 4:
                break
    assert count == 4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    run()
