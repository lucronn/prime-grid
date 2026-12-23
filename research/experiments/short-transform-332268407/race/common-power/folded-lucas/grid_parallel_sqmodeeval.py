"""Recover normalized characteristic multiplicities via smooth fixed-point traces."""
from collections import Counter
from math import gcd, lcm, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, nmod_mat, nmod_poly

from grid_parallel_sqcross import HEIGHT, S, T, combined, thresholds
from grid_parallel_sqjoint import halves, signed_product
from grid_parallel_sqmodes import combine, power, read, valuation
from grid_parallel_sqsplits import v_at


def delta(modulus, ell, s, index):
    """Integer difference of fixed-point counts at an index."""
    z = pow(fmpz(5), index*ell**(s-1), modulus)
    return (pow(z, ell, modulus)-1).gcd(modulus) - (z-1).gcd(modulus)


def averaged_modes(modulus, ell, s, other):
    """Recover both multiplicities using a full ordinary trace period."""
    multiplier = pow(fmpz(5), ell**(s-1)*(5-ell)**other, modulus)
    total = lifted = period = 0
    z = fmpz(1)
    while True:
        z = z*multiplier % modulus
        total += (z-1).gcd(modulus)
        lifted += (pow(z, ell, modulus)-1).gcd(modulus)
        period += 1
        if z == 1:
            break
    assert total % period == 0 and (lifted-total) % ((ell-1)*period) == 0
    return total//period, (lifted-total)//((ell-1)*period), period


def full_period(ell, s, primes, rest):
    """Check the ordinary series and its base-five Cartier kernel."""
    d = ell**s
    modulus = fmpz(prod(primes)*rest)
    indices = [(p-1)//d for p in primes]
    period = lcm(*(ell*m for m in indices))
    series = [0]
    step = pow(fmpz(5), d//ell, modulus)
    z = fmpz(1)
    for n in range(1, 2*period+1):
        z = z*step % modulus
        value = (pow(z, ell, modulus)-1).gcd(modulus) - (z-1).gcd(modulus)
        coefficient = int(value % 5)**4 % 5
        assert coefficient == sum(n % m == 0 and n % (ell*m) != 0 for m in indices)
        series.append(coefficient)
    assert series[:period] == series[period:2*period]
    assert series.index(1) == min(indices)

    x = nmod_poly([0, 1], 5)
    denominator = 1-x**period
    period_poly = nmod_poly(series[:period], 5)
    expected = nmod_poly([], 5)
    for m in indices:
        expected += denominator//(1-x**m) - denominator//(1-x**(ell*m))
    assert expected == period_poly
    rank = period - denominator.gcd(period_poly).degree()
    assert rank >= sum(ell*m//3 for m in indices)

    # At this depth all translations occur as sections with offsets < 5**depth.
    stride = 5
    while stride < period:
        stride *= 5
    inverse = pow(stride, -1, period)
    matrix = nmod_mat(period, period, 5)
    for offset in range(period):
        shift = inverse*offset % period
        for j in range(period):
            entry = series[(stride*j+offset) % period]
            assert entry == series[shift+j]
            matrix[offset, j] = entry
    assert matrix.rank() == rank
    print("Base, modulus, first degree, period, Cartier rank",
          ell, modulus, min(indices), period, rank)
    factors = {int(p): e for p, e in modulus.factor()}
    other = max(valuation(p-1, 5-ell) for p in factors)
    u, w, trace_period = averaged_modes(modulus, ell, s, other)
    assert read(power(combine(factors), d//ell), ell) == (u, w)
    print("Averaging period, u, w", trace_period, u, w)


def ladder(modulus, ell, s, top, other):
    """Sample only the varying dominant exponent, keeping the other saturated."""
    q = 5-ell
    z = pow(fmpz(5), ell**(s-1)*q**other, modulus)
    first = previous = (z-1).gcd(modulus)
    ratio = fmpz(0)
    positions = []
    for a in range(s, top+1):
        z = pow(z, ell, modulus)
        now = (z-1).gcd(modulus)
        difference = now-previous
        if difference % 5:
            b = valuation(int(difference), q)
            positions.append((a, b))
            denominator = first*ell**a
            assert difference % denominator == 0
            ratio += difference//denominator
        else:
            assert difference == 0
        previous = now
    return positions, ratio


def coordinates(label, ell):
    return (label.a, label.b) if ell == 2 else (label.b, label.a)


def shift_rank(found, s):
    """Complementary shifts of the finite difference in the second exponent."""
    support = {(a-s, b-1) for a, b in found}
    for x, y in sorted(support):
        points = [(i, j) for i in range(x+1) for j in range(y+1)]
        indices = {point: i for i, point in enumerate(points)}
        matrix = nmod_mat(len(points), len(points), 5)
        for row, (i, j) in enumerate(points):
            for a, b in support:
                column = indices.get((x+i-a, y+j-b))
                if column is not None:
                    matrix[row, column] = 1
        rank = matrix.rank()
        assert rank*len(support) >= len(points)
        print("Marked shift, matrix size, rank", (x, y), len(points), rank)


def triple_scan(labels, a0, b0):
    """Use only fixed-point counts modulo five, probing every third boundary."""
    modulus = prod((label.n for label in labels), start=fmpz(1))
    z = pow(fmpz(5), 2**(a0-1)*3**(b0-1), modulus)
    trace = int((z-1).gcd(modulus) % 5)
    discrete = {1: 0, 2: 1, 4: 2, 3: 3}
    hits = []
    checkpoints, extra = 1, 0
    for ell, s in ((2, a0), (3, b0)):
        candidates = sorted((coordinates(item, ell)[0], item.r) for item in labels
                            if coordinates(item, ell)[0] >= s)
        position = s-1
        for start in range(0, len(candidates), 3):
            block = candidates[start:start+3]
            end = block[-1][0]
            last = pow(z, ell**(end-position), modulus)
            final_trace = int((last-1).gcd(modulus) % 5)
            checkpoints += 1
            number = discrete[final_trace*pow(trace, -1, 5) % 5]
            assert number <= len(block)
            for index, (exponent, r) in enumerate(block):
                if number == 0:
                    break
                if number == len(block)-index:
                    hits.extend(row for _, row in block[index:])
                    break
                z = pow(z, ell**(exponent-position), modulus)
                position = exponent
                current = int((z-1).gcd(modulus) % 5)
                extra += 1
                if current != trace:
                    assert current == 2*trace % 5
                    hits.append(r)
                    number -= 1
                trace = current
            position, z, trace = end, last, final_trace
    return sorted(hits), checkpoints, extra


def rows():
    total = positive = multiple = checkpoints = extra = 0
    for h in range(7, 84, 2):
        groups = halves(h)
        row = groups[2]+groups[3]
        a0, b0 = thresholds(row)
        modulus = prod((label.n for label in row), start=fmpz(1))
        primes = [label for label in row if label.n.is_prime()]
        hits, base, detail = triple_scan(row, a0, b0)
        assert hits == [p.r for p in primes if p.a >= a0 or p.b >= b0]
        checkpoints += base
        extra += detail
        for ell, s in ((2, a0), (3, b0)):
            q = 5-ell
            top = max(coordinates(item, ell)[0] for item in row)
            other = (b0 if ell == 2 else a0)-1
            found, ratio = ladder(modulus, ell, s, top, other)
            expected = sorted(coordinates(item, ell) for item in primes
                              if coordinates(item, ell)[0] >= s)
            assert found == expected
            assert ratio % ell**s == sum(q**b for _, b in expected)
            if h == 33 and ell == 2:
                shift_rank(found, s)
            multiple += len(expected) >= 2
            positive += len(expected)
            total += sum(coordinates(item, ell)[0] >= s for item in row)
    print("Full rows, covered labels, prime positions, sides with multiple hits",
          39, total, positive, multiple)
    print("Triple checkpoints incl. initial, extra", checkpoints, extra)


def timings():
    for h in (33, 51, 83):
        sides = halves(h)
        row = sides[2]+sides[3]
        a, b = thresholds(row)
        labels = [i for i in row if i.a >= a or i.b >= b]
        methods = [lambda: triple_scan(labels, a, b), lambda: combined(labels, a, b),
                   lambda: signed_product(labels)]
        samples = [[], [], []]
        for trial in range(3):
            for offset in range(3):
                i = (trial+offset) % 3
                start = process_time()
                methods[i]()
                samples[i].append(1000*(process_time()-start))
        print("H, labels, median CPU ms triple, joint, separate",
              h, len(labels), [round(median(group), 4) for group in samples])


def products():
    # Compare directly to the cycle multiplicities on smaller products.
    windows = samples = nonzero = 0
    for height in range(7, 34, 2):
        groups = halves(height)
        labels = groups[2]+groups[3]
        factors = [{int(p): e for p, e in label.n.factor()} for label in labels]
        for i in range(len(labels)-2):
            selected = labels[i:i+3]
            modulus = prod((label.n for label in selected), start=fmpz(1))
            combined = Counter()
            for parts in factors[i:i+3]:
                combined.update(parts)
            counts = combine(combined)
            for ell, side in groups.items():
                s = min(coordinates(item, ell)[0] for item in side)
                top = max(coordinates(item, ell)[0] for item in labels)
                other = max(coordinates(item, ell)[1] for item in labels)
                q = 5-ell
                found, ratio = ladder(modulus, ell, s, top, other)
                k = ell**(s-1)
                u, w = read(power(counts, k), ell)
                assert w == k*ratio*(u-w)
                if w:
                    assert valuation(w, q) == min(b for _, b in found)
                    nonzero += 1
                for item in selected:
                    a, b = coordinates(item, ell)
                    if a < s:
                        continue
                    # A zero section at q**(b-1), followed by q**b.
                    for j in (b-1, b, b+1):
                        value = delta(modulus, ell, s, ell**(a-s)*q**j)
                        assert (int(value % 5)**4 % 5) == int(item.n.is_prime() and j >= b)
                        samples += 1
            windows += 1
    print("Three-label products, nonzero multiplicities, section checks",
          windows, nonzero, samples)


def target():
    def log2(z):
        return arb(z).log()/arb(2).log()

    for ell, s in ((2, S), (3, T)):
        first = 4*HEIGHT+log2(36)-s*log2(ell)
        rank = first+log2(ell)-log2(3)
        print("Base, lower log2 degree, lower log2 rank", ell, first, rank)
    for ell, s, lo, hi in ((2, S, 13_050_000, 13_150_000),
                           (3, T, 39_250_000, 39_350_000)):
        amin = 4*(v_at(hi) if ell == 2 else lo)+2-s
        bmin = 4*(lo if ell == 2 else v_at(hi))+2
        assert (amin+1)*bmin > 4_300_000_000_000_000
        print("Base, rectangular shift count at least", ell, (amin+1)*bmin)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    started = process_time()
    target()
    full_period(2, 3, (73, 97), 13**2*37)
    full_period(3, 3, (433, 2917), 13**2*37)
    products()
    rows()
    timings()
    print("CPU seconds", round(process_time()-started, 4))
