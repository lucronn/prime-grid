"""Divisor-pair orientation, exact dyadic endpoints and clipped dilation ranks."""

from collections import Counter
from itertools import product
from math import factorial, gcd, isqrt

from flint import ctx

from primitive import divide, divisors, phi
from quadratic_line_cartier import ideal_points
from quadratic_line_middle import divisors as factored_divisors
from quadratic_line_proth_fold import X_BITS
from quadratic_line_radius_code import Decoder
from smooth import row_rank
from theta_decode import Field, powers


def selected(d):
    if d == 1 or d % 2 == 0:
        return False
    delta = d-1 if d % 4 == 1 else d+1
    return delta//(delta & -delta) % 4 == 1


def labels():
    stats = Counter()
    decoder = Decoder(362)
    for k, wheel, u in product(range(4, 10), (1, 7), range(1, 12, 2)):
        width = 2*4**k
        a = width-1
        limit = isqrt(width-2)//(wheel*u)
        if not limit:
            continue
        ordinary = adjusted = truth = 0
        for t in range(1, limit+1, 2):
            w = wheel*u*t
            n = a*a-width*w*w
            factors = factored_divisors(n)
            assert n % (4*width) == 1+width and len(factors) % 2 == 0
            assert n % (width//2-1) and n % (width//2+1)
            for i, d in enumerate(factors[:len(factors)//2]):
                e = factors[-1-i]
                assert d*e == n and d < e
                assert (d*d % width == 1) == (d == 1)
                assert selected(d) != selected(e)
                stats["pairs"] += 1
            count = sum(map(selected, factors))
            assert count*2 == len(factors)
            assert count % 2 == sum(factors)//2 % 2
            points = ideal_points(n)
            odd = sum(y % 2 for _, y in points) % 2
            keep = gcd(a, w) % 4 == 1
            assert odd == (count % 2)*keep
            tag = decoder.tags[t//2]
            if count % 2:
                ordinary ^= tag
                if keep:
                    adjusted ^= tag
            if odd:
                truth ^= tag
            stats["labels"] += 1
            stats["sign differences"] += odd != count % 2
        assert adjusted == truth
        stats["batches"] += 1
        stats["wrong unadjusted words"] += ordinary != truth
    assert stats["batches"] == 65 and stats["labels"] == 1528
    assert stats["wrong unadjusted words"]
    # Fixed residues can occur once the low word or upper endpoint changes.
    for d in (15, 17):
        assert d*(d+32) < 31**2 and d*(d+32) % 64 == 1
        assert (d+32)**2 % 32 == d*d % 32 == 1
    for d, e in ((15, 79), (17, 145)):
        assert d*e > 31**2 and d*e % 128 == 33
        assert d*d % 32 == 1 and selected(d) and selected(e)
    assert 97 % 32 == 1 and not selected(97) and divisors(97) == [1, 97]
    print("Radius divisor selector", dict(stats))


def orbit_sum(field, value, length):
    """Start at Frobenius exponent two, then cancel pairs of complete traces."""
    current = field.power(value, 4)
    cycles, tail = divmod(length, field.degree)
    result = trace = 0
    for i in range(field.degree):
        trace ^= current
        if i < tail:
            result ^= current
        current = field.mul(current, current)
    assert trace in (0, 1)
    return result ^ (trace if cycles % 2 else 0)


def endpoint(field, z, s):
    if z == 1:
        return 0, 0, 1
    v = field.mul(z, field.inverse(1 ^ field.power(z, 4)))
    multiplier = field.inverse(z) ^ z
    half = field.power(z, 1 << ((s-1) % field.degree))
    end = field.mul(half, half)
    middle = field.mul(1 ^ end, orbit_sum(field, v, s-3))
    return field.mul(multiplier, middle), field.mul(multiplier, half), field.mul(end, field.inverse(z))


def endpoints():
    stats = Counter()
    for degree in (3, 4, 32):
        field = Field(degree) if degree != 32 else Decoder(1).field
        phases = range(1, field.order+1) if degree != 32 else [field.alpha]
        for z in phases:
            table = powers(field, z, 1 << 12)
            literal = 0
            for i in range(1, len(table), 2):
                if selected(i):
                    literal ^= table[i]
                if i >= 7 and i & (i+1) == 0:
                    s = i.bit_length()
                    middle, pair, single = endpoint(field, z, s)
                    assert middle ^ pair ^ single == literal
                    stats["endpoint checks"] += 1
                    stats["missing pair"] += (middle ^ single) != literal
                    stats["missing last"] += (middle ^ pair) != literal
                    stats["at one"] += z == 1
            assert (X_BITS-1) % degree == 0
            middle, pair, single = endpoint(field, z, 2*X_BITS)
            answer = 1 if z == 1 else field.mul(field.power(z, 3), field.inverse(1 ^ field.mul(z, z)))
            assert middle ^ pair ^ single == answer
            stats["target phase checks"] += 1
    assert stats["missing pair"] and stats["missing last"] and stats["at one"]
    print("Dyadic endpoint", dict(stats))


def folds():
    stats = Counter()
    for s in range(5, 11):
        width = 1 << s
        selected_rows = [d for d in range(1, width, 2) if selected(d)]
        series = sum(1 << d for d in selected_rows)
        square = sum(1 << (2*d) for d in selected_rows)
        left = square ^ (series << 1) ^ (series >> 1)
        product_bits = left ^ (left << 4) ^ (left << 8) ^ (left << 12)
        assert product_bits % (1 << (width-1)) == 1 << 2
        clipped = bytearray(width)
        rectangle = bytearray(width)
        for k, d in product(range(1, width, 2), selected_rows):
            if k*d < width:
                clipped[k*d] ^= 1
            rectangle[k*d % width] ^= 1
            stats["rectangle pairs"] += 1
        for n in range(1, width, 2):
            assert clipped[n] == sum(map(selected, divisors(n))) % 2
            assert rectangle[n] == 1
            stats["odd coefficients"] += 1
            stats["rectangle errors"] += clipped[n] != rectangle[n]
    assert stats["rectangle errors"]
    for period, radical in ((9, 3), (25, 5), (49, 7), (225, 15)):
        for d in (1, 2, 4):
            for order in divisors(period):
                word = 0
                for j in range(period):
                    k = 5+8*j
                    if gcd(k, period) == 1:
                        word ^= 1 << (k*d % order)
                assert divide(word, phi(order))[1] == int(order == radical)
                stats["unit cycles"] += 1
    print("Dilation controls", dict(stats))


def ranks():
    stats = Counter()
    for width, base in product((512, 2048, 8192), (3, 5, 7, 11, 15, 17, 31, 37)):
        period = base**2
        cyclotomic = phi(period)
        degree = cyclotomic.bit_length()-1
        top = width*width-1
        previous = first = None
        rows = []
        for k in range(width//4+1, width//2, 2):
            if gcd(k, period) != 1:
                continue
            end = top//k
            if first is None:
                first = previous = end
                continue
            if first-end >= degree:
                break
            word = 0
            for d in range(end+1, previous+1):
                if selected(d) and gcd(d, period) == 1:
                    word ^= 1 << (d % period)
            if word:
                rows.append(divide(word, cyclotomic)[1])
            previous = end
        assert row_rank(rows) == len(rows)
        stats["independent differences"] += len(rows)
        a2 = (width-1)**2
        d0 = next(d for d in range(3, width, 2) if selected(d) and gcd(d, period) == 1)
        low = a2//(d0+1)+1
        low += (pow(d0, -1, width)-low) % width
        rows = []
        for k in range(low, (a2-1)//d0+1, width):
            if d0*(k-low)//width >= degree:
                break
            if gcd(k, period) != 1:
                continue
            assert [d for d in range(1, (a2-1)//k+1, 2)
                    if selected(d) and gcd(d, period) == 1] == [d0]
            j, remainder = divmod(a2-k*d0, width)
            assert j > 0 and not remainder
            rows.append(divide(1 << (j % period), cyclotomic)[1])
        assert row_rank(rows) == len(rows)
        stats["independent filtered rows"] += len(rows)
    assert all(stats.values())
    print("Primitive phase ranks", dict(stats))


def bounds():
    assert 41_003+2**16+82_292_746//16 < 2**23
    assert 12*7 < 9*10
    assert 2**30*9**42 < factorial(42)
    assert 42*2**(41*23) < 2**949
    assert 2**(980-23)-2**(980-30)-2**949 > 2**(980-24)
    assert 2*513-1078 < -28-23
    assert 985-1975 < -28-23 and 2+2*985 < 1975
    first = X_BITS-1078-1-24-1
    second = X_BITS-1975-24
    assert first > 166_095_300 and second > 166_094_400
    assert 8*320*10**9*365*86400 < 2**67
    print("Rank log2 floors and one-bit streaming year floors",
          first, second, first-67, second-67)


if __name__ == "__main__":
    ctx.threads = 1
    bounds()
    labels()
    endpoints()
    folds()
    ranks()
