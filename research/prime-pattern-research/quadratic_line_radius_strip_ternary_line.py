"""Ternary progression sizes, exceptional marks, proof prices and small controls."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import ceil, factorial, gcd, isqrt, prod

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_cubic_proof import trace
from quadratic_line_radius_strip_dense import floor_interval


EXPONENT = 104_795_164
Y = 2**25
SLOTS = 2**23
EPS = F(1, 2**100)
SQUARE = F(".0066899224")


def log_interval(q):
    """Natural log of (q+1)/(q-1), with a geometric tail bound."""
    lower = 2*sum(F(1, (2*i+1)*q**(2*i+1)) for i in range(40))
    return lower, lower+F(4, q**81)


def wheel():
    # The nonsquare endpoint needs a one-integer extension of the small range.
    counts, sums = prime_quotients(25)
    bins = [(j, counts[2**j]-counts[2**(j-1)], sums[2**j]-sums[2**(j-1)])
            for j in range(3, 26)]
    weight = sum(j*c for j, c, _ in bins)
    deficit = sum(c-F(s, 2**j) for j, c, s in bins)
    low_bits = weight-2*deficit
    high_bits = weight-deficit/log_interval(3)[1]
    assert 48_000_000 < low_bits < high_bits < 49_000_000
    print("log2 P bounds", float(low_bits), float(high_bits))
    cut = isqrt(Y)
    small = [p for p in range(2, Y//cut+1) if counts[p] != counts[p-1]]
    start = F(prod(p-1 for p in small), prod(small))
    scale = 10**12
    lower = upper = 0
    for i in range(1, cut):
        a, b = Y//(i+1), Y//i
        c = counts[b]-counts[a]
        if c:
            s = sums[b]-sums[a]
            lower += c*c*scale//s
            upper += ceil(F(((a+b-1)*c-s)*scale, (a-1)*(b-1)))
    assert 0 < lower < upper < scale
    lo = start*sum(F(-upper, scale)**k/factorial(k) for k in range(14))
    hi = start*sum(F(-lower, scale)**k/factorial(k) for k in range(13))
    print("Wheel primes, log bounds, V bounds", counts[Y]-2, lower, upper, float(lo), float(hi))
    assert F(".032") < lo < hi < F(".033")
    return lo, hi


def supply(vlo, vhi):
    l2, h2 = log_interval(3)
    l3, h3 = log_interval(2)
    l54, h54 = log_interval(9)
    bits_lo, bits_hi = EXPONENT*l3/h2, EXPONENT*h3/l2
    assert 166_096_405 < bits_lo < bits_hi < 166_096_406
    assert (EXPONENT-1)*h3 < 166_096_404*l2
    assert 2*EXPONENT*l3-h2 > 99_999_999*(3*h2+h54)
    assert 2*EXPONENT*h3 < 100_000_001*(3*l2+l54)
    assert 166_096_405-49_000_000-4 > 117_000_001
    assert 166_096_406-48_000_000-4 < 119_000_000
    lo = 1/(vhi*2*EXPONENT*h3)
    hi = 1/(vlo*(2*EXPONENT*l3-h2))
    print("log2 D, heuristic density and per 2^23", float(bits_lo), float(lo),
          float(hi), float(SLOTS*lo), float(SLOTS*hi))
    return lo, hi


def errors():
    assert 117_000_000-256 > 116_999_700
    factor = 2*(1+EPS)/(F(".032")*116_999_700*F(".693147"))
    tail = F(4, 25*Y)+F(1, Y*Y-1)
    small = factor*tail
    assert 111_000_000-117_000_000 < -150
    assert 1+2*166_096_406-2*111_000_000-117_000_000 < -150
    large = F(1, 2**128)+F(2, 2**150)
    charge = SLOTS*(small+large)*(1+EPS)
    assert charge < F("4e-8")
    print("Per slot, uniform-window debit", float(small+large), float(charge))


def median(p):
    l2, h2 = log_interval(3)
    lower, upper = p+p*p/2, p+p*p/(2*(1-p))
    count = ceil(h2/lower)
    assert (count-1)*upper < l2
    return count


def prices(lo, hi):
    b = 166_096_404
    bits = 332_192_812
    chunks = (bits+3)//4
    paths = {"rational": (4*(chunks-1)+1, chunks-1+14, 5),
             "trace": (b+EXPONENT+1, b+EXPONENT-2, 2)}
    trials = median(hi), median(lo)
    slots = 2047*4096
    assert slots < SLOTS and 2047+12 == 2059
    conditional, _ = floor_interval(F(".87"), 12, 11)
    assert conditional*F(26, 27) < F(1, 2) < conditional*F(80, 81)-EPS
    print("Conditional floor after 4 bases", float(conditional*F(80, 81)-EPS))
    print("Direct trial model, mean floor trials", trials, median(F(".87")/SLOTS))
    for name, (squares, products, attempts) in paths.items():
        for ratio in (F(1), F(3, 2), F(2)):
            path = (squares+ratio*products)*SQUARE
            free = 290*86400-attempts*path-F(slots, 1000)
            print(name, float(ratio), "days/path, seconds/reply and interval",
                  round(float(path/86400), 5), free//23, free//2059)
            if name == "trace":
                years = [((n+1)*path+75*86400+F(n, 1000))/(365*86400) for n in trials]
                print("Direct trace years", *(round(float(y), 1) for y in years))
    assert F(2047+4, 2**128) < EPS
    print("Random bytes for 2047 windows, four bases",
          2047*((119_000_000+128)//8), 4*((bits+128+7)//8))


def positive(n, form):
    result = 0
    for z in range(1, isqrt((n-1)//form)+1, 2):
        square = n-form*z*z
        x = isqrt(square)
        result += x % 2 and x*x == square
    return result


def trial(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def pairs(n):
    return sum(n % i == 0 for i in range(1, isqrt(n)+1))


def small_flags():
    stats = Counter()
    for n in range(5, 8192, 8):
        mark = positive(n, 4) % 2
        assert mark == pairs(n) % 2
        square_case = False
        for f in range(1, isqrt(n)+1, 2):
            p, rem = divmod(n, f*f)
            if rem or not trial(p):
                continue
            power = 0
            while f % p == 0:
                f //= p
                power += 1
            square_case = power % 2 == 0
            break
        assert mark == square_case
        stats["inputs"] += 1
        stats["prime"] += trial(n)
        stats["composite mark"] += mark and not trial(n)
    bad = {}
    for b in (5, 7, 9, 11):
        x = 2**b
        for k in range(x//2+5, x, 8):
            n = 1+x*k
            flag = positive(n, 16) % 2
            if flag != trial(n):
                bad.setdefault("false" if flag else "miss", (b, k, n))
    assert len(bad) == 2
    print("Small flags, dyadic counterexamples", dict(stats), bad)


def miniature(a, offset, stats):
    d, p = 3**a, 35
    step = 8*d*p
    # Select the offset explicitly without using the trace implementation's CRT.
    c = next(1+4*d*(p//7)*v for v in range(1, 14, 2)
             if (1+4*d*(p//7)*v) % 7 == offset)
    first = (d*d//2-c)//step+1
    last = (d*d-1-c)//step
    labels = [c+step*j for j in range(first, last+1)]
    flags = []
    for n in labels:
        assert d*d < 2*n < 2*d*d and gcd(n, step) == 1 and n % 8 == 5
        bit = positive(n, 4) % 2
        prime = trial(n)
        assert bit == pairs(n) % 2 and (not prime or bit)
        for base in range(2, 11):
            r = pow(base, (n-1)//3, n)
            certified = (r*r+r+1) % n == 0
            assert not certified or prime
            assert not prime or certified == (r != 1)
            stats["rational tests"] += 1
            stats["unlucky prime base"] += prime and not certified
        if offset == 2:
            assert prime == (trace(a, (n-1)//(4*d), n, (3*n-13)//7) == n-1)
            stats["trace checks"] += 1
        flags.append(bit)
        stats["labels"] += 1
        stats["primes"] += prime
        stats["composite marks"] += bit and not prime
    # Independent square lists on the common residue class, before the interval cut.
    table = defaultdict(list)
    for x in range(1, d, 2):
        table[x*x % step].append(x*x)
    norms = sorted(xx+4*z*z for z in range(1, d//2+1, 2)
                   for xx in table.get((c-4*z*z) % step, ()))

    def coefficient(i, j):
        return (bisect_right(norms, labels[j-1])-bisect_left(norms, labels[i])) % 2

    for width in (1, 2, 4, 8):
        for i in range(len(labels)-width+1):
            left, right = i, i+width
            answer = coefficient(left, right)
            assert answer == sum(flags[left:right]) % 2
            stats["windows"] += 1
            if answer:
                while right-left > 1:
                    mid = (left+right)//2
                    if coefficient(left, mid):
                        right = mid
                    else:
                        left = mid
                assert flags[left]
                stats["found"] += 1


if __name__ == "__main__":
    prices_bounds = supply(*wheel())
    errors()
    prices(*prices_bounds)
    small_flags()
    stats = Counter()
    for exponent in range(6, 10):
        for residue in (1, 2):
            miniature(exponent, residue, stats)
    assert stats["unlucky prime base"]
    print("Dense interval controls", dict(stats))
