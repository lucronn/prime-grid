"""Bit-cell, quadratic discrepancy and folded scalar checks for 23 replies."""

from cmath import exp, pi
from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt
from random import Random

from quadratic_line_radius_bilateral import address, positive_parity


RUNS = (170, 84, 42, 20, 10, 4)
GROUPS = 6
VERTICES = 2048
TAPS = GROUPS*VERTICES*453
BITS = 166_096_414
H_LO = 82_292_758-47_641_987


def blocks():
    result = [list(range(1, 330, 2))+list(range(330, 453))]
    start = 0
    for width in RUNS:
        result.append(list(range(start, start+width)))
        start += width
    return result


def local_controls():
    stats = Counter()
    for p in (11, 13, 17):
        allowed = list(range(2, p-1))+[0]
        tables = [Counter(), Counter(), Counter()]
        for a, b, c in product(range(p), repeat=3):
            values = (a, (a+b) % p, (a+c) % p, (a+b+c) % p)
            stats["draws"] += 1
            if any(v not in allowed for v in values):
                continue
            stats["accepted"] += 1
            for table, indices in zip(tables, ((0,), (0, 1), (0, 3))):
                table[tuple(values[i] for i in indices)] += 1
        t = F(2, p)
        lower, upper = 1-6*t*t/(1-4*t), 1/(1-4*t)
        for arity, table in zip((1, 2, 2), tables):
            total = sum(table.values())
            size = (p-2)**arity
            values = [F(size*table[key], total) for key in product(allowed, repeat=arity)]
            assert min(values) >= lower and max(values) <= upper
            assert sum(values) == size
            variance = sum((v-1)**2 for v in values)/size
            assert variance <= (1-lower)*(upper-1)
            assert sum(v**16 for v in values)/size <= 1+120*upper**14*variance
            stats["likelihoods"] += size
    print("Screened pairs", dict(stats))


def cells():
    stats = Counter()
    for e, p, h in ((11, 7, 11), (13, 17, 7), (15, 7, 29)):
        x, q = 2**e, p*h
        for wheel, residue in product((1, 3), range(p)):
            signed = [2*(residue+p*k)-q for k in range(h)]
            powers = [address(wheel*y) for y in signed if x*(wheel*y)**2 < (x-1)**2]
            for width in range(1, 7):
                for high in range(width+1):
                    low = width-high
                    buckets = Counter((v >> (e-3-high), v % (1 << low)) for v in powers)
                    for (index, _), count in buckets.items():
                        mass = (sqrt(index+1)-sqrt(index))*x/(x-1)/2**(high/2+low)
                        assert count <= h*mass+4
                        stats["nonempty"] += 1
                        stats["unrounded failures"] += count > h*mass
                    stats["histograms"] += 1
    assert stats["unrounded failures"]
    print("Cofactor cells", dict(stats))


def bilinear():
    stats = Counter()
    for q, p in ((21, 7), (35, 7), (55, 11)):
        for step, wheel in product((1, p), (1, 5)):
            length = q//step
            for width in (2, 3, 4):
                size = 1 << (width-1)
                for end in range(width+1, 10):
                    modulus, radius = 1 << end, 1 << (end-width)
                    root = exp(2j*pi/modulus)
                    phases = [root**k for k in range(modulus)]
                    spectral = [0j]*size
                    near = matched = 0
                    for h in range(1-length, length):
                        delta = step*h
                        slope = wheel**2*delta
                        intercept = slope*(delta-q)//2
                        hits = 0
                        for u in range(q):
                            first = address(wheel*(2*(u+delta)-q))
                            second = address(wheel*(2*u-q))
                            difference = slope*u+intercept
                            assert first-second == difference
                            stats["differences"] += 1
                            close = min(difference % modulus, -difference % modulus) < radius
                            same = first % modulus//radius == second % modulus//radius
                            assert not same or close
                            matched += same and 0 <= u+delta < q
                            hits += close
                            stats["carry failures"] += same != (difference % modulus < radius)
                            for frequency in range(1, size):
                                spectral[frequency] += phases[frequency*difference % modulus]
                        if h:
                            assert hits*modulus*abs(slope) <= (
                                (abs(slope)*q+2*modulus)*(2*radius+abs(slope)))
                        near += hits
                    mass = (2*length-1)*q*size
                    for frequency in range(1, size):
                        reduced = modulus//(frequency & -frequency)
                        bound = 2*length*(2*length+reduced)*q*(q+reduced)/reduced
                        assert abs(spectral[frequency])**2 <= bound+1e-5
                        mass += 2*(size-frequency)*spectral[frequency].real
                        stats["Fourier bounds"] += 1
                    assert matched <= near <= 2.5*mass/size**2+1e-5
                    stats["window tests"] += 1
    assert stats["carry failures"]
    print("Bilinear controls", dict(stats))


def miniature(e, h, random):
    x, q, mask = 1 << e, 7*h, (1 << (e-3))-1
    stats = Counter()
    rows = [list() for _ in RUNS+(0,)]
    for _ in range(GROUPS):
        while True:
            base, b, c = (random.randrange(7) for _ in range(3))
            local = [base, base+b, base+c, base+b+c]
            if all(((x-1)**2-x*(1+2*j)**2) % 7 for j in local):
                break
        start, stride = random.randrange(h), random.randrange(h)
        positions = []
        for i in range(4*453):
            z = (start+i*stride) % h
            j = z+h*((local[i % 4]-z)*pow(h, -1, 7) % 7)
            y = (1+2*j+q) % (2*q)-q
            label = (x-1)**2-x*y*y
            if label <= 0:
                positions.append(None)
                continue
            power = address(y)
            assert label == 1+x*(8*(mask-power)+5) and mask-power == mask ^ power
            positions.append(power)
            stats["positive"] += 1
        for row, subset in zip(rows, blocks()):
            row.extend(positions[4*block+v] for block in subset for v in range(4)
                       if positions[4*block+v] is not None)
    for powers in rows:
        odd = [power for power, count in Counter(powers).items() if count % 2]
        stats["cancelled visits"] += len(powers)-len(odd)
        if e == 13:
            def marker(power):
                return positive_parity(1+x*(8*(mask-power)+5))

            direct = sum(map(marker, powers)) % 2
            assert direct == sum(map(marker, odd)) % 2
            for width in range(1, 8):
                cells = {}
                for power in odd:
                    key = power % (1 << width)
                    if key in cells:
                        del cells[key]
                    else:
                        cells[key] = power
                stats["wrong low-only sums"] += sum(map(marker, cells.values())) % 2 != direct
        else:
            for cut in (32, 64, 92):
                assert len({v >> cut for v in odd}) == len(odd)
                assert len({v % (1 << cut) for v in odd}) == len(odd)
                stats["matching ranks"] += 1
        stats["rows"] += 1
    if e == 13:
        assert stats["wrong low-only sums"] and stats["cancelled visits"]
    print("Signed miniature", e, dict(stats))


def bounds():
    getcontext().prec = 45
    n, m = 2**20, VERTICES
    ell = 1-D(2*m)/n
    variance = m*comb(m, 2)*D(".265")*(D(2)/n)**2/ell**2
    log_moment = 2*120*variance/ell**14
    transfer = (log_moment/16).exp()/D(".76936")**(D(30)/16)
    assert transfer < 2
    pairs = comb(TAPS, 2)
    eps = D(2)**-110
    failure = GROUPS*1_937_662*(D(2*m)/n+D(2)**-128)**6+D(2)**-100
    assert H_LO == 34_650_771 and failure < D("4.14e-8")
    print("Variance sum, log moment, transfer, sampling", variance, log_moment, transfer, failure)
    for width in (32, 64, 80):
        low = D(pairs)/2**width
        high = low*(D("1.25")+width*D(2).ln()/4)
        both = low+high+eps
        all_splits = (width+1)*(D("1.25")+width*D(2).ln()/8)*low+eps
        print("Width, low and high expected pairs, both, all splits",
              width, low+eps, high+eps, both, all_splits)
        if width == 64:
            assert all_splits < D(".00038")
    # The middle frequency denominator, orthogonality ratio, and high slope.
    assert 34_650_500-128 > 34_650_000
    assert H_LO+82_292_758-84_000_000 > 32_000_000
    assert 2*755_450+82_292_760 < 84_000_000-190_000
    assert 82_292_760*D(2).ln()+1 < 2**26
    exponent = D(15)/16
    for width in (96, 104, 112, 128):
        series = BITS*D(12)**exponent+D(2)**(27*exponent)/(1-D(2)**-exponent)
        gap = 2*pairs*series/D(2)**(width*exponent)
        assert gap+failure+eps < D(".00005")
        print("Sliding width, conditional on sampling, including exhaustion",
              width, gap+eps, gap+failure+eps)


def budgets():
    seen, unique, visits = set(), [], []
    total = 0
    for row in blocks():
        seen.update(row)
        unique.append(len(seen)*GROUPS*VERTICES)
        size = len(row)*GROUPS*VERTICES
        total += size
        visits.append(total+size-1)
    assert unique[-1] == TAPS and max(visits) == 7_716_863
    print("Cached slot counts, bytes, visit ratio", unique, TAPS//8, max(visits)/TAPS)
    k, square = 83_048_208, D(".0066899224")
    for doubling in (D(0), D(".001"), square):
        path = (4*k-1)*square+2*k*doubling
        budget = 290*86400-2*path-D(GROUPS*2**20)/1000
        print("Seconds per cached bit, seconds per visit",
              budget/TAPS, budget/max(visits))


if __name__ == "__main__":
    local_controls()
    cells()
    bilinear()
    rng = Random(23453)
    miniature(13, 23, rng)
    miniature(127, 2**61-1, rng)
    bounds()
    budgets()
