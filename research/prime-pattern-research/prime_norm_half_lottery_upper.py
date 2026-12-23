"""Contract the high and middle digits of the clipped weighted pair sum."""

from collections import Counter
from itertools import product
from math import comb, gcd, isqrt

from prime_norm_half_jump import positive, rank
from prime_norm_half_lottery_cut import coefficient, phase
from primitive import divisors
from theta_decode import Field


def split(items, size, high, middle, base):
    width = size//high
    groups = [[{} for _ in range(middle)] for _ in range(high)]
    for position, weight in items:
        p, r = divmod(position % size, width)
        s, digit = divmod(r, base*middle)
        i, low = divmod(digit, base)
        key = low+base*s
        groups[p][i][key] = groups[p][i].get(key, 0) ^ weight
    return groups


def cumulative(groups):
    prefix = [{}]
    for group in groups:
        row = prefix[-1].copy()
        for key, value in group.items():
            row[key] = row.get(key, 0) ^ value
        prefix.append(row)
    return prefix


def three_cuts(field, left, right, size, high, middle, base):
    width = size//(high*middle)
    lhs = split(left, size, high, middle, base)
    rhs = split(right, size, high, middle, base)
    prefix = [cumulative(groups) for groups in rhs]
    totals = [0, 0, 0]
    unfiltered = 0
    for p, groups in enumerate(lhs):
        first = prefix[-1-p]
        second = prefix[(-2-p) % high]
        for i, bucket in enumerate(groups):
            boundary = middle-i
            for x, value in bucket.items():
                a = width-1-x
                b, c = a-base, a-base+width
                totals[0] ^= field.mul(value, first[boundary].get(a, 0))
                totals[1] ^= field.mul(value, first[-1].get(b, 0) ^ first[boundary].get(b, 0))
                totals[2] ^= field.mul(value, second[-1].get(c, 0) ^ second[boundary].get(c, 0))
                unfiltered ^= field.mul(value, first[-1].get(a, 0))
    return totals, unfiltered


def high_hasse(field, left, right, size, high, order, stats):
    """Vandermonde on the top digits, retaining both possible low degrees."""
    width = size//high
    low = order % width
    result = 0
    for (x, a), (y, b) in product(left, right):
        p, r = divmod(x % size, width)
        q, s = divmod(y % size, width)
        first = comb(p+q, high-1) & 1 and (r+s) & low == low
        second = comb(p+q, high-2) & 1 and (r+s) & (width+low) == width+low
        if first and second:
            stats["Hasse cancellations"] += 1
        if first != second:
            result ^= field.mul(a, b)
            stats["high wrap"] += p+q >= high
    return result


def signed(field):
    counts = positive(24*12*1024+7)
    stats = Counter()
    for size, middle, base in product((256, 512, 1024), (2, 4, 8), (1, 2)):
        odd = 175 if (size, middle, base) == (1024, 2, 1) else 7
        step = base*odd
        unit = pow(odd, -1, size)
        weight = phase(7, 7, 4*step, 4*size, 2)
        order = size-1-(middle-1)*base
        for origin in (0, 1, 3):
            limit = size+origin+(middle-1)*step
            assert 2*limit < 3*size
            bound = isqrt(2*limit)+2
            indices = range(-bound, bound+1)
            first = [u*(3*u-1)//2 for u in indices if u*(3*u-1)//2 <= limit]
            second = [8*t*t+3*t for t in indices if 8*t*t+3*t <= limit]
            assert len(set(first)) == len(first) and len(set(second)) == len(second)
            direct = Counter(x+y for x, y in product(first, second))
            core = 0
            for i, j in product(range(middle), range(2)):
                n = origin+i*step+j*size
                assert direct[n] == counts[96*n+31]
                core ^= field.power(2, 2*i+j) if direct[n] % 2 else 0
                stats["core"] += 1
                stats["nonunits"] += gcd(96*n+31, 35) > 1
            spills = sum(direct[origin+i*step+2*size] for i in range(middle))
            stats["spills"] += spills
            for shift in (0, size//3, size-1):
                left = [(unit*x+shift, field.power(2, weight(4*x))) for x in first]
                right = [(unit*(y-origin)+order-shift, field.power(2, -weight(4*(origin-y))))
                         for y in second]
                actual = coefficient(field, left, right, size, order)
                if not spills:
                    assert actual == core
                    stats["clean"] += 1
                else:
                    stats["spill errors"] += actual != core
                for high in (2, 4, 8):
                    cuts, wrong = three_cuts(field, left, right, size, high, middle, base)
                    assert cuts[0] ^ cuts[1] ^ cuts[2] == actual
                    assert high_hasse(field, left, right, size, high, order, stats) == actual
                    for i, cut in enumerate(cuts):
                        stats["live", i] += bool(cut)
                    stats["no comparison errors"] += actual != wrong
                    stats["words"] += 1
    assert all(stats[key] for key in ("Hasse cancellations", "clean", "spills", "spill errors",
                                      "no comparison errors", "high wrap", "nonunits"))
    assert all(stats["live", i] for i in range(3))
    print("signed", dict(stats))


def rank_checks():
    tests = Counter()
    for high, middle in product((2, 4, 8), repeat=2):
        for carry, overflow in ((0, 0), (1, 0), (1, 1)):
            kernel = []
            for p, i in product(range(high), range(middle)):
                q = (-1-overflow-p) % high
                kernel.append(sum(1 << (q*middle+j) for j in range(middle)
                                  if (i+j >= middle) == carry))
            size = high*middle
            assert rank(kernel) == high*(middle-carry)
            # Remove a private row at each end, then identify a pair of low keys.
            for removed in range(3):
                columns = [(1 << i) | (1 << size) for i in range(size)]
                for i in range(removed):
                    columns[i] = columns[-1]
                matrix = [0]*(size+1)
                for i, row in enumerate(kernel):
                    output = 0
                    for j in range(size):
                        if row >> j & 1:
                            output ^= columns[j]
                    for j in range(size+1):
                        if columns[i] >> j & 1:
                            matrix[j] ^= output
                actual = rank(matrix)
                assert actual >= rank(kernel)-2*removed
                tests["rank loss"] += actual < rank(kernel)
                tests["matrices"] += 1
    assert tests["rank loss"]
    print("rank", dict(tests))


def slope_products():
    stats = Counter()
    for size, wheel, base, freq in product((256, 512), (3, 5), (1, 2, 4), (3, 16, 48)):
        modulus = size//base
        length = 8
        signed = range(-16, 17)
        slopes = [2*b+1 for b in range(8)]
        targets = Counter(freq*h % modulus for h in range(1, length))
        direct = 0
        for slope in slopes:
            inverse = pow(wheel*slope, -1, modulus)
            for h in range(1, length):
                for r in signed:
                    if r and (freq*h*inverse-r) % modulus == 0:
                        direct += 1
        grouped = wrong = 0
        for m in range(-240, 241):
            if not m:
                continue
            count = sum(d in slopes and abs(m//d) <= 16 for d in divisors(abs(m)))
            grouped += count*targets[wheel*m % modulus]
            wrong += count*int(bool(targets[wheel*m % modulus]))
        assert direct == grouped
        stats["cases"] += 1
        stats["products"] += direct
        stats["alias errors"] += wrong != direct
    assert stats["alias errors"]
    print("products", dict(stats))


def physical():
    k = 166_096_420
    n, m = k-18, 2*k-32
    max_base = k-48_000_461
    for h, missing, penalty in ((22_000_000, max_base, 121_500_000),
                                (78_000_000, 0, 9_550_000)):
        assert 2*h+32+n < m-missing and 2*h+28 < m-max_base-22
        assert m-h > k+4 and max_base+23 < n
        moment = (m-missing-n+29*(2**19-1)+18)//19
        assert missing+moment+34 < penalty
        failure = 2*h+53+penalty-n
        assert failure < -540_001
        assert 2+5*560_000+(m+21)//21 < 18_620_000
        lost = h+25+18_620_000-(n-h-25)
        assert lost < (0 if missing else 9_000_000)
        print("high bits, frequency loss, failure, erased-column exponent",
              h, missing+moment+34, failure, lost)


if __name__ == "__main__":
    physical()
    signed(Field(3))
    rank_checks()
    slope_products()
