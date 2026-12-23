"""Tiny exact CRT, carry, Hasse and conic displacement controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod

from prime_norm_half_lottery_packed_residues import character
from prime_norm_prefix import H
from prime_norm_window_endpoints import tagged
from structure import primes_through


def horizontal(i):
    return (3*i*i+i)//2


def vertical(t):
    return 8*t*t+3*t


def local(p, e):
    roots = {}
    for t in range(p):
        roots.setdefault(vertical(t) % p, []).append(t)
    return [(i, t) for i in range(p) for t in roots.get((e-horizontal(i)) % p, ())]


def centered(x, period):
    return (x+period//2) % period-period//2


def nearest(numerator, denominator):
    return (2*numerator+denominator)//(2*denominator)


def digit(p, modulus, grid, i, t, shift=0, correct=True):
    """Low first. The second rounding accounts for its actual carry."""
    scale = pow(modulus//p, -1, p)
    x = i*scale % p
    y = t*scale % p
    a = nearest(grid*x+shift, p)
    residual = x if correct else 0
    b = nearest(grid*y-residual+shift, p)
    return (a+grid*b) % (grid*grid)


def windows(energy):
    r = isqrt(96*energy+4)
    y = isqrt(32*energy+9)
    return ((-((r+2)//12), (r-2)//12),
            (-((y+3)//16), (y-3)//16))


def direct(energy):
    (left, right), (low, high) = windows(energy)
    assert horizontal(left-1) > energy >= horizontal(left)
    assert horizontal(right+1) > energy >= horizontal(right)
    assert vertical(low-1) > energy >= vertical(low)
    assert vertical(high+1) > energy >= vertical(high)
    return {(i, t) for i in range(left, right+1) for t in range(low, high+1)
            if horizontal(i)+vertical(t) == energy}


def rows():
    stats = Counter()
    for primes in ((5,), (5, 7), (7, 13), (5, 7, 11), (5, 7, 11, 13)):
        modulus = prod(primes)
        grid = 1 << (16*modulus*len(primes)).bit_length()
        expected = {}
        observed = {}
        for j, e in enumerate(sorted({0, 1, 2, 4, 8, 17, modulus//9, modulus//4,
                                      *(-31*pow(96, -1, p) % p for p in primes)})):
            points = direct(e)
            singular = gcd(96*e+31, modulus) > 1
            stats["singular"] += singular
            stats["labels"] += 1
            stats["sites"] += len(points)
            tables = []
            for p in primes:
                scale = (modulus//p)*pow(modulus//p, -1, p)
                table = []
                for i, t in local(p, e):
                    word = digit(p, modulus, grid, i, t)
                    bad = digit(p, modulus, grid, i, t, correct=False)
                    coarse = digit(p, modulus, 8, i, t)
                    table.append((i*scale, t*scale, word, bad, coarse))
                    stats["fixed axis"] += (6*i+1) % p == 0 or (16*t+3) % p == 0
                tables.append(table)
            clipped = windows(e)
            corner = sum(max(f(a), f(b)) for f, (a, b)
                         in zip((horizontal, vertical), clipped))
            certified = e < modulus and corner < e+modulus
            hits = set()
            for combination in product(*tables):
                u, v, word, wrong, coarse = map(sum, zip(*combination))
                i = centered(u, modulus)
                t = centered(v, modulus)
                assert (horizontal(i)+vertical(t)-e) % modulus == 0
                stats["tuples"] += 1
                stats["both wraps"] += u >= modulus and v >= modulus
                stats["negative"] += i < 0 or t < 0
                x = nearest(centered(word, grid)*modulus, grid)
                y = nearest(centered(word, grid*grid)*modulus, grid*grid)
                assert (x, y) == (i, t)
                diff = centered(wrong*modulus-t*grid*grid, modulus*grid*grid)
                stats["carry error"] += 2*abs(diff) > len(primes)*modulus*grid
                stats["low precision"] += (nearest(centered(coarse, 8)*modulus, 8),
                                           nearest(centered(coarse, 64)*modulus, 64)) != (i, t)
                (left, right), (low, high) = clipped
                if left <= x <= right and low <= y <= high:
                    hits.add((i, t))
            if not certified:
                stats["undersized"] += hits != points
                continue
            assert hits == points
            if not singular:
                expected[j] = len(points)
                observed[j] = len(hits)
        assert tagged(expected) == tagged(observed)
        stats["tagged rows"] += 1
    for key in ("singular", "fixed axis", "negative", "both wraps", "carry error",
                "low precision", "undersized"):
        assert stats[key]
    print("signed CRT", dict(stats))


def mesh():
    fixed = [11, 3001, 500009, 8388593]
    for p in fixed:
        assert all(p % i for i in range(2, isqrt(p)+1))
    mesh_primes = [p for p in primes_through(524999) if p >= 1489 and p not in fixed]
    assert max(Q(b, a) for a, b in zip(mesh_primes, mesh_primes[1:])) == Q(1693, 1669)
    reach = 2**14
    for p in fixed:
        assert p*mesh_primes[0] <= reach
        reach = p*mesh_primes[-1]
    assert reach > 2**42
    small, large, tolerance = Q(".266"), Q(".270"), Q(".11")
    assert small*Q(1693, 1669) < large
    assert 12655525+(H-36+42-332121519)//27+1 < 12660000
    assert 12660000 < Q(".19")*2**26
    assert 12**2*(small*(1-tolerance)-Q(".00001"))**2 > Q("8.000032")
    assert 3*16**2*(small*(Q(".5")-tolerance)-Q(".00001"))**2 > Q("8.000032")
    for ratio in (small, large):
        i_max = ratio*(1+tolerance)
        t_max = ratio*(Q(".5")+tolerance)
        assert Q(3, 2)*i_max**2+8*t_max**2+Q(".00001") < Q(1, 12)+ratio
    for bits in (18, 26):
        print("grid, cyclic bits", H//2-18+bits, H-36+2*bits)
    print("tuning", len(mesh_primes), reach, float(small*Q(1693, 1669)))


def clip(word, grid, half):
    """The two upper windows translated to the end of each digit."""
    shifted = (word-grid*(half//2)-half) % (grid*grid)
    high, low = divmod(shifted, grid)
    return low >= grid-2*half and high >= grid-half


def cyclic_words(primes, energy, grid, fault=None):
    modulus = prod(primes)
    support = Counter({0: 1})
    factors = []
    for p in primes:
        target = energy+int(fault == "mixed" and p == primes[-1])
        terms = [digit(p, modulus, grid, i, t, correct=fault != "carry")
                 for i, t in local(p, target)]
        if fault == "sign" and p == primes[-1]:
            terms = [-x % (grid*grid) for x in terms]
        updated = Counter()
        for x, multiplicity in support.items():
            for y in terms:
                updated[(x+y) % (grid*grid)] += multiplicity
        support = updated
        factors.append(terms)
    return support, factors


def hasse(terms, period):
    """Explicit expansion after substituting X=1+z, modulo z^period."""
    result = 0
    for term in terms:
        row = 1
        shift = term % period
        while shift:
            step = shift & -shift
            row ^= row << step
            shift -= step
        result ^= row
    return result


def valuation(word, period):
    return (word & -word).bit_length()-1 if word else period


def shift_rank(vector, period):
    basis = {}
    mask = (1 << period)-1
    for _ in range(period):
        row = vector
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
        vector = ((vector << 1) & mask) | (vector >> (period-1))
    return len(basis)


def hasse_tests():
    stats = Counter()
    for primes in ((5,), (5, 7), (5, 7, 11)):
        for grid in (8, 16, 32):
            period = grid*grid
            for energy in (0, 1, 2, 4, 7, 8, 11, 17):
                counts, factors = cyclic_words(primes, energy, grid)
                odd = [d for d, mult in counts.items() if mult % 2]
                orders = []
                for p, terms in zip(primes, factors):
                    order = valuation(hasse(terms, period), period)
                    radix = 1 << p.bit_length()
                    if radix <= grid:
                        assert len(set(d % (grid*radix) for d in terms)) == len(terms)
                        assert order < grid*radix
                        stats["local projections"] += 1
                    orders.append(order)
                assert valuation(hasse(odd, period), period) == min(period, sum(orders))
                for half in (2, 4):
                    offset = -grid*(half//2)-half
                    target = grid*(grid-half)+grid-2*half
                    answer = sum(clip(x, grid, half) for x in odd) % 2
                    poly = hasse([x+offset for x in odd], period)
                    assert (poly >> target) & 1 == answer
                    stats["Hasse reads"] += 1
                    stats["odd"] += answer
                    if grid <= 16:
                        shifts = sum((sum(clip(x+j, grid, half) for x in odd) % 2) << j
                                     for j in range(period))
                        expected = max(0, period-sum(orders)-grid*(half-1)-(2*half-1))
                        assert shift_rank(shifts, period) == expected
                        stats["translate ranks"] += 1
                        stats["constant"] += expected <= 1
                for fault in ("mixed", "sign", "carry"):
                    wrong, _ = cyclic_words(primes, energy, grid, fault)
                    def total(table):
                        return sum(m for x, m in table.items() if clip(x, grid, 2))
                    stats[fault] += total(counts) != total(wrong)
                stats["missing wrap"] += sum(mult for x, mult in counts.items()
                                              if x >= period-grid and clip(x, grid, 2))
    assert all(stats[k] for k in ("odd", "mixed", "sign", "carry", "missing wrap"))
    print("cyclic mask", dict(stats))


def scaled():
    stats = Counter()
    for size, primes in ((64, (5, 13, 17)), (128, (5, 877))):
        modulus = prod(primes)
        assert Q(".266") <= Q(modulus, size*size) <= Q(".270")
        for half in (2, 4, 8, 16, 32):
            grid = size*half
            rows_by_slot = {}
            counts_by_slot = {}
            for j in range(9):
                energy = size*size//12+j-4
                points = direct(energy)
                counts, _ = cyclic_words(primes, energy, grid)
                actual = sum(c for x, c in counts.items() if clip(x, grid, half))
                if len(primes)+1 <= 2*Q(".11")*half:
                    assert actual == len(points), (size, half, energy, actual, points)
                    stats["certified"] += 1
                    stats["sites"] += actual
                else:
                    stats["coarser"] += 1
                    stats["coarse changes"] += actual != len(points)
                rows_by_slot[j] = len(points)
                counts_by_slot[j] = actual
            if len(primes)+1 <= 2*Q(".11")*half:
                assert tagged(rows_by_slot) == tagged(counts_by_slot)
                stats["rows"] += 1
    print("sized boxes", dict(stats))



def chord(p, label, i, t):
    distance = ((12*i)**2+3*(16*t)**2) % p
    size = p-character(-3, p)
    if not distance:
        return size if i % p == t % p == 0 else 0
    return 1+character(3*distance*(4*label-distance), p)


def chord_tests():
    stats = Counter()
    for p in primes_through(31)[2:]:
        for e in range(p):
            label = (96*e+31) % p
            if label == 0:
                continue
            points = local(p, e)
            size = len(points)
            assert size == p-character(-3, p)
            histogram = Counter(((a-i) % p, (b-t) % p)
                                for i, t in points for a, b in points)
            total = 0
            for i, t in product(range(p), repeat=2):
                count = chord(p, label, i, t)
                assert histogram[i, t] == count
                total += count
                stats["displacements"] += 1
                if (i or t) and (144*i*i+768*t*t) % p == 0:
                    stats["isotropic"] += 1
                    assert count == 0
            assert total-size == size*size-size
            for t in range(p):
                # Odd-multiplicity roots of A*x²+C over the algebraic closure.
                # The coefficient below the leading one detects every nonzero shift.
                constants = [v*pow(144, -1, p) % p
                             for v in (768*t*t, 768*t*t-4*label) if v % p]
                assert len(set(constants)) == len(constants) in (1, 2)
                degree = 2*len(constants)
                for shift in range(1, p):
                    assert degree*shift % p != 0
                    stats["shifted root sets"] += 1
    for primes in ((5, 7), (5, 11), (7, 13), (5, 7, 11)):
        modulus = prod(primes)
        for e in (0, 1, 3, 4, 8, 11, 13):
            label = 96*e+31
            if gcd(label, modulus) != 1:
                continue
            points = [(i, t) for i, t in product(range(modulus), repeat=2)
                      if (horizontal(i)+vertical(t)-e) % modulus == 0]
            full = Counter((centered(a-i, modulus), centered(b-t, modulus))
                           for i, t in points for a, b in points)
            for radius in (1, 3, 7, 11):
                near = sum(c for (i, t), c in full.items() if 0 < max(abs(i), abs(t)) <= radius)
                formula = sum(prod(chord(p, label, i, t) for p in primes)
                              for i in range(-radius, radius+1)
                              for t in range(-radius, radius+1) if i or t)
                assert near == formula
                stats["boxes"] += 1
                main = Q(0)
                for mask in range(1 << len(primes)):
                    selected = [p for j, p in enumerate(primes) if mask >> j & 1]
                    weight = prod(Q(p-character(-3, p), p*p) for p in selected)
                    off = prod(Q((p-character(-3, p))*(p-character(-3, p)-1), p*p)
                               for p in primes if p not in selected)
                    main += weight*off
                assert main == Q(len(points), modulus)**2
                stats["main terms"] += 1
            for grid in (32, 128, 512):
                counts, _ = cyclic_words(primes, e, grid)
                lost = len(points)-sum(c % 2 for c in counts.values())
                pairs = sum(c*(c-1) for c in counts.values())
                assert lost <= pairs
                radius = (len(primes)+1)*modulus//grid
                assert pairs <= sum(c for (i, t), c in full.items()
                                    if 0 < max(abs(i), abs(t)) <= radius)
                stats["lost"] += lost
                stats["collision panels"] += 1
    print("chords", dict(stats))


def threshold_tests():
    stats = Counter()
    for p in primes_through(31)[2:]:
        for numerator in range(p):
            errors = [p*nearest(numerator+u, p)-(numerator+u)
                      for u in range(-p//2+1, p//2+1)]
            assert sorted(errors) == list(range(-(p//2), p//2+1))
            assert sum(errors) == 0
            stats["dithers"] += len(errors)
            for r in (1, 2, 3, 4):
                moment = Q(sum(x**(2*r) for x in errors), p**(2*r+1))
                assert moment <= Q(prod(range(1, 2*r, 2)), 12**r)
                stats["moments"] += 1
    for dyadic in (2, 4, 8, 16, 32):
        assert len({vertical(t) % dyadic for t in range(dyadic)}) == dyadic
        for i in range(dyadic):
            assert (horizontal(i+dyadic)-horizontal(i)) % dyadic == dyadic//2
            stats["lost dyadic bit"] += 1
        for e in range(dyadic):
            for modulus in (5, 7, 35):
                # A short, nonintegral number of odd periods after the dyadic test.
                length = dyadic*(modulus+3)
                roots = {vertical(t) % dyadic: t for t in range(dyadic)}
                pairs = Counter()
                for i in range(-length//2, length//2):
                    first = (roots[(e-horizontal(i)) % dyadic]+length//2) % dyadic-length//2
                    for t in range(first, length//2, dyadic):
                        pairs[i % modulus, t % modulus] += 1
                assert sum(pairs.values()) == length*length//dyadic
                assert sum(abs(v*modulus**2-length*length//dyadic)
                           for v in pairs.values()) <= 3*modulus**3*length
                stats["incomplete averages"] += 1
    for start in (31, 127, 511):
        for step in (96, 480, 3360):
            length = 19
            for turn in range(4):
                n0 = start+96*35*turn
                top = isqrt(n0+(length-1)*step)
                upper = sum(length*gcd(q, step)//q+1 for q in range(1, top+1)
                            if n0 % gcd(q, step) == 0)
                sites = 0
                for a in range(length):
                    value = n0+a*step
                    divisors = sum(value % q == 0 for q in range(1, isqrt(value)+1))
                    actual = len(direct((value-31)//96))
                    assert actual <= 12*divisors
                    sites += actual
                assert sites <= 12*upper
                stats["hyperbola"] += 1
    assert shift_rank((1 << 64)-1, 64) == 1
    assert shift_rank(0, 64) == 0
    print("short moments", dict(stats))


def prices():
    h = 12_660_000
    for s, r in ((17, 96), (18, 256)):
        half = 2**s
        threshold = Q(".11")*half-1
        bound = Q(prod(range(1, 2*r, 2))*h**r, 12**r)/threshold**(2*r)
        assert bound < Q(1, 2**(141 if s == 17 else 528))
        assert 28*2*r+2*r*10+2000 < H//2-18-117698032
        assert Q(h, 2)/threshold < 2**10
        assert Q(".27")*(1+Q(h+2, 2*half)) < 16
        assert Q("9.51")*16**2 < Q(".266")*2**14
        print("extra bits, moment, whole-row upper log2", s, 2*r,
              86+1-(141 if s == 17 else 528))
    assert 2*Q(9400)**2/h > 13
    assert Q(".27")*2*9401/2**17 < Q(".04")
    assert 4*Q(".04")**2*12/Q(".266") < Q(".289")
    assert Q(39, 1000)*(H-38) > h
    assert Q(".0925")-Q(".315")*Q(".039")*Q("3.6") == Q(".048274")
    assert Q(".990726")+Q(69035, H-38) < Q(".99094")
    assert 12*h*2**28 < 2**56
    assert 1+245000000 < 2**28
    print("chord ceiling", float(4*Q(".04")**2*12/Q(".266")))



def projection_tests():
    stats = Counter()
    for p in primes_through(31)[2:]:
        inverse = pow(12, -1, p)
        for energy in range(p):
            label = (96*energy+31) % p
            if label == 0:
                continue
            points = [((6*i+1) % p, (16*t+3) % p) for i, t in local(p, energy)]
            active = 0
            for a, b in [(1, c) for c in range(p)]+[(0, 1)]:
                dual = (3*a*a+4*b*b)*inverse % p
                hist = Counter((a*r+b*y) % p for r, y in points)
                odd = {v for v, count in hist.items() if count % 2}
                expected = {v for v in range(p) if v*v % p == label*dual % p}
                if not dual:
                    expected = set(range(1, p))
                    stats["isotropic"] += 1
                assert odd == expected
                active += bool(odd)
                stats["directions"] += 1
            sign = character(-3, p)
            assert active == (p-sign)//2+1+sign
            assert len(points) % 2 == 0
            stats["zero"] += 1
    print("directions", dict(stats))


def small_law():
    """Compare error moments on complete and shortened dyadic fibers."""
    stats = Counter()
    for primes in ((5, 7), (7, 11), (5, 7, 11)):
        modulus = prod(primes)
        for p in primes:
            for q in primes:
                for grid in (32, 64):
                    for mode in ("low", "high"):
                        def error(i, t, prime):
                            inv = pow(modulus//prime, -1, prime)
                            n = (grid*i if mode == "low" else grid*t-i)*inv
                            return -centered(n, prime)
                        dyadic = 8
                        roots = {vertical(t) % dyadic: t for t in range(dyadic)}
                        period = p if p == q else p*q
                        for size in (period, period+2):
                            total = 0
                            for i in range(size):
                                first = roots[(1-horizontal(i)) % dyadic]
                                for t in range(first, dyadic*size, dyadic):
                                    total += error(i, t, p)*error(i, t, q)
                            mean = Q(total, p*q*size*size)
                            expected = Q(p*p-1, 12*p*p) if p == q else 0
                            if size == period:
                                assert mean == expected
                                stats["complete"] += 1
                            else:
                                assert abs(mean-expected) <= Q(4, size)
                                stats["short"] += 1
                                stats["shifted"] += mean != expected
    print("fiber correlations", dict(stats))



if __name__ == "__main__":
    mesh()
    rows()
    scaled()
    hasse_tests()
    threshold_tests()
    small_law()
    chord_tests()
    projection_tests()
    prices()
