"""Carry-free checks and integer log bounds for compatible degree packing."""

from collections import Counter
from math import gcd, isqrt, prod

from prime_norm_half_lottery_common_guard import (
    F_BITS, LIMIT, ROWS, UNIT, ceildiv, census,
)
from structure import primes_through


def character(a, p):
    value = pow(a, (p-1)//2, p)
    return value if value <= 1 else -1


def local_size(p, label):
    assert label % p
    correction = character(label, p)*(1+character(3, p))
    return (p+2-character(-3, p)+correction)//4


def check_local():
    counts = Counter()
    for p in primes_through(311)[2:]:
        squares = {x*x % p for x in range(p)}
        triples = {3*x % p for x in squares}
        sizes = Counter((x+y) % p for x in squares for y in triples)
        for n in range(1, p):
            actual = sizes[n]
            assert actual == local_size(p, n)
            assert p-1 <= 4*actual <= p+5
            counts["units"] += 1
            counts["axis needed"] += 4*actual != p-character(-3, p)
            counts["above p+3"] += 4*actual > p+3
        assert 4*sizes[p-1] == p+2+character(-1, p)
    assert counts["axis needed"] and counts["above p+3"]
    print("local", dict(counts))


def codebook(s, primes):
    """Build ranks locally, then enumerate the mixed-radix toy code."""
    tables = []
    for p in primes:
        horizontal = {u*(3*u-1)//2 % p for u in range(p)}
        complement = {(s-8*t*t-3*t) % p for t in range(p)}
        table = {b: i for i, b in enumerate(sorted(horizontal & complement))}
        if (96*s+31) % p:
            assert len(table) == local_size(p, 96*s+31)
        tables.append((p, table))
    codes = {}
    for b in range(prod(primes)):
        rank = 0
        for p, table in tables:
            digit = table.get(b % p)
            if digit is None:
                break
            rank = rank*len(table)+digit
        else:
            codes[b] = rank
    size = prod(len(table) for _, table in tables)
    assert sorted(codes.values()) == list(range(size))
    return codes


def signed_lists(clip):
    bound = isqrt(clip)+1
    indices = range(-bound, bound+1)
    left = [u*(3*u-1)//2 for u in indices]
    right = [8*t*t+3*t for t in indices]
    return [a for a in left if a <= clip], [g for g in right if g <= clip]


def encode(left, right, wheel, s, codes, width):
    x, y = [], []
    for a in left:
        high, b = divmod(a, wheel)
        if b in codes:
            x.append(width*high+codes[b])
    for g in right:
        b = (s-g) % wheel
        if b in codes:
            y.append(width*((g-s+b)//wheel)-codes[b])
    return x, y


def cyclic(left, right, period):
    """Recover integer counts, including coincident inputs and wrapped sums."""
    bits = max(1, (len(left)*len(right)).bit_length())
    x = sum(1 << (bits*(i % period)) for i in left)
    y = sum(1 << (bits*(i % period)) for i in right)
    digits = x*y
    mask = (1 << bits)-1

    def read(index):
        i = index % period
        return ((digits >> (bits*i)) & mask) + ((digits >> (bits*(i+period))) & mask)

    return read


def ternary(i):
    return sum(int(digit)*3**j for j, digit in enumerate(reversed(bin(i)[2:])))


def multiplex(panel, wheel, blocks, expected, use_ternary):
    width = max(len(codes) for _, codes, _, _ in panel)
    scale = 3**(len(panel)-1).bit_length()
    x, y, requests = [], [], []
    for i, (target, codes, left, right) in enumerate(panel):
        tag = ternary(i) if use_ternary else i
        a, g = encode(left, right, wheel, target % wheel, codes, width)
        x.extend(scale*j+tag for j in a)
        y.extend(scale*j+tag for j in g)
        requests.append((target, scale*width*(target//wheel)+2*tag))
    read = cyclic(x, y, scale*width*blocks)
    return sum(read(i) != expected[target] for target, i in requests)


def check_toys():
    counts = Counter()
    for clip in (73, 173, 379, 853):
        left, right = signed_lists(clip)
        expected = Counter(a+g for a in left for g in right)
        low = 7*clip//10
        for wheel in (5, 11, 17, 35, 55, 91, 143, 455):
            primes = [p for p in primes_through(wheel) if wheel % p == 0]
            assert prod(primes) == wheel
            blocks = ceildiv(2*clip-low+1, wheel)
            panel = []
            for s in range(wheel):
                start = low+(s-low) % wheel
                if start > clip:
                    continue
                codes = codebook(s, primes)
                width = len(codes)
                counts["codes"] += width
                x, y = encode(left, right, wheel, s, codes, width)
                counts["negative"] += sum(j < 0 for j in y)
                read = cyclic(x, y, width*blocks)
                if blocks > 1:
                    short = cyclic(x, y, width*(blocks-1))
                for target in range(start, clip+1, wheel):
                    index = width*(target//wheel)
                    assert read(index) == expected[target]
                    counts["ordinary"] += 1
                    if blocks > 1:
                        counts["short failures"] += short(index) != expected[target]
                    if gcd(96*target+31, wheel) == 1:
                        panel.append((target, codes, left, right))
                    else:
                        counts["nonunit"] += 1
            sample = sorted(panel)[:5]
            assert len(sample) == 5
            assert multiplex(sample, wheel, blocks, expected, True) == 0
            counts["multiplex"] += len(sample)
            counts["integer tag failures"] += multiplex(sample, wheel, blocks, expected, False)
    assert all(counts[k] for k in ("integer tag failures", "short failures", "negative"))
    print("packed", dict(counts))


def price():
    shared = range(38_000_000, 38_500_001, 25_000)
    individual = range(230_000_000, 230_500_001, 25_000)
    small = (7, 53, 367, 65537)
    endpoints = {*shared, *individual, *small}
    split = census(1, endpoints)
    inert = census(5, endpoints)

    def bracket(x):
        count, lo, hi = [split[x][i]+inert[x][i] for i in range(3)]
        return count, lo//UNIT, ceildiv(hi, UNIT)

    for x in small:
        primes = primes_through(x)[2:]
        count, lo, hi = bracket(x)
        assert len(primes) == count and lo < prod(primes).bit_length() <= hi
    assert 2**22 < 2*ROWS < 2**23 and 3**23 < 2**37
    assert 12**3 < 2**11 and 12**5 < 2**18 and 401411 < 2**19
    for grid, budget, correction in ((shared, LIMIT, 11), (individual, F_BITS, 18)):
        x = max(t for t in grid if bracket(t)[2] <= budget)
        assert x+grid.step in grid
        count, lo, hi = bracket(x)
        print("first", grid.start, bracket(grid.start), "budget", budget)
        print("chosen", x, (count, lo, hi), "neighbor", bracket(x+grid.step))
        lower = F_BITS+18-4-2*count
        upper = F_BITS+19+correction-2*count
        print("per product log bounds", lower, upper)
        if grid is individual:
            print("separate, multiplex upper", upper+23, upper+37)
            assert F_BITS-upper-37 > 25_000_000
        else:
            assert F_BITS-upper > 4_000_000


if __name__ == "__main__":
    check_local()
    check_toys()
    price()
