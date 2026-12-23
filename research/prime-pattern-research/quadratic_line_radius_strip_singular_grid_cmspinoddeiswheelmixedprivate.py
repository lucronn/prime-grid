"""Check the private low-product criterion and exact conditional populations."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, gcd

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import rectangle
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import universal
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmixedtower import rank


def gap_check(stats):
    elements = universal(256)
    points = [(n, a, b) for n, row in elements.items() for a, b in row]
    for (n, a, b), (m, f, g) in combinations(points, 2):
        delta = n-m
        gap = a*b-f*g
        u, v = b-g, a-f
        x, y = b+g, a+f
        assert (u*x+2*v*y, u*y+v*x) == (delta, 2*gap)
        assert (u*u-2*v*v)*(x*x-2*y*y) == delta*delta-8*gap*gap != 0
        stats["gap checks"] += 1
        if not delta:
            assert gap % 32
            stats["equal energies"] += 1
            stats["short equal-energy collisions"] += int(gap % 4 == 0)


def rows(terms, h):
    # Keep multiplicity even for inputs that will cancel in characteristic two.
    for m in range(1, 2*h//3+1, 2):
        for (a, b), (f, g) in product(terms.get(2*h-3*m, ()), terms.get(m, ())):
            yield a*b, 3*f*g


def populations(h, wheel, lower, step):
    groups = defaultdict(list)
    for t in range(lower+1, lower+step, 4):
        value = h*h-2*t*t
        if value % 32 == 15 and value % 3 == 1 and gcd(value, wheel) == 1:
            groups[t % 3].append(t)
    return groups


def compare(h, wheel, starts, step, raw, stats):
    dyadic = step & -step
    survivors = sum(gcd(h*h-2*i*i, wheel) == 1 for i in range(wheel))
    for j in range(3, dyadic.bit_length()):
        base = 1 << j
        full = defaultdict(list)
        for x, y in raw:
            full[(x+y) % base].append((x % base, y % base))
        for known in sorted({1, wheel}):
            fibers = defaultdict(list)
            for t in starts:
                fibers[t % base, t % known].append(t)
            for (residue, _), choices in fibers.items():
                expected = step//(3*wheel*base)*(survivors if known == 1 else 1)
                assert len(choices) == expected
                stats["CRT fibers"] += 1
                contributions = full[residue]
                private = len({x for x, _ in contributions}) == len(contributions)
                assert private == (len({y for _, y in contributions}) == len(contributions))
                matrix = []
                for t in choices:
                    vector = 0
                    for x, y in raw:
                        if x+y in (t, t+step):
                            vector ^= 1 << (x % base)
                    matrix.append(vector)
                actual_rank = rank(matrix)
                nonempty = sum(bool(v) for v in matrix)
                odd = sum(v.bit_count() % 2 for v in matrix)
                stats["odd roots"] += odd
                if private:
                    assert actual_rank == nonempty >= odd
                    stats["private fibers"] += 1
                else:
                    stats["reused indices"] += 1
                    stats["rank below nonempty"] += int(actual_rank < nonempty)
                for bound in (1, 2, 4):
                    if private and actual_rank <= bound:
                        assert odd <= bound
                    stats["small-rank checks"] += 1


def miniature(wheel):
    stats = Counter()
    size = 192*wheel
    terms = universal(2*size)
    for h in range(1, size, 2):
        if h % 8 not in (1, 7):
            continue
        left, right = rectangle(2*h//size, 1, 1)
        step = (right-left)*size//8
        raw = list(rows(terms, h))
        for edge in (left, -right):
            lower = edge*size//4
            for starts in populations(h, wheel, lower, step).values():
                compare(h, wheel, starts, step, raw, stats)
    assert stats["reused indices"] and stats["rank below nonempty"] and stats["private fibers"]
    print("Wheel", wheel, dict(stats))


def divisor_parts(x, y):
    """Prime ideal norms and exponents for (x+y sqrt(2))."""
    norm = abs(x*x-2*y*y)
    rational = 1
    factors = []
    p = 2
    while norm > 1:
        if p*p > norm:
            p = norm
        exponent = 0
        while norm % p == 0:
            exponent += 1
            norm //= p
        if exponent:
            rational *= exponent+1
            if p == 2:
                factors.append((2, exponent))
            elif p % 8 in (3, 5):
                assert exponent % 2 == 0
                factors.append((p*p, exponent//2))
            else:
                common = gcd(x, y)
                minimum = 0
                while common % p == 0:
                    minimum += 1
                    common //= p
                assert 2*minimum <= exponent
                factors.extend(((p, minimum), (p, exponent-minimum)))
        p += 1
    return rational, factors


def second_moment():
    stats = Counter()
    length = 256
    for e in range(65):
        local = sum((j+1)**6 for j in range(e+1))
        ramified = sum((j+1)**6 for j in range(2*e+1))
        assert local <= ramified <= local*local <= comb(e+4224, e)
        stats["local powers"] += 1
    for k in range(-7, 8):
        total = 0
        for x in range(-128, 129):
            if not x:
                continue
            y = 16*k
            rational, factors = divisor_parts(x, y)
            count = 1
            small = [(1, 1)]
            for q, e in factors:
                count *= e+1
                small = [(norm*q**i, weight*(i+1)**6)
                         for norm, weight in small for i in range(e+1)
                         if norm*q**i <= length]
            assert count*count <= 4*sum(weight for _, weight in small)
            stats["ideal checks"] += 1
            stats["rational undercount"] += count > rational
            total += count*count
        stats["largest gap moment"] = max(stats["largest gap moment"], total)
    assert stats["rational undercount"]
    print("Moments", dict(stats))


def exponents():
    k, d, free = 166490646, 111490646, 4000000
    # The norm exponent is rounded up, and both ordered factor pairs are charged.
    individual = 40 + 4*65536 + (2*k+6+15)//16
    pairs = k+2 + 2*(free+3) + 2*individual
    failure = 7 + pairs + free+2 - (2*k-d-28)
    assert failure < -700000
    assert 90*(free+1)*2 < 2**30
    assert all((e+1)**16 <= 16**16 * 2**e for e in range(64))
    print("Bits per side", individual, "pairs", pairs, "exception exponent", failure)
    free = 18000000
    moment_bits = k+7+27*65**2
    joint_failure = moment_bits + 80 + 3*free + 15 - (2*k-d-28)
    assert 694*(k+3)+1000 < 1000*2**27
    assert joint_failure < -850000
    assert 90*(free+1)*2 < 2**32
    print("Wide cut", k-free, "exception exponent", joint_failure,
          "rank exponent", free-47730-110)
    second_moment()


if __name__ == "__main__":
    stats = Counter()
    gap_check(stats)
    assert stats["short equal-energy collisions"]
    print("Gaps", dict(stats))
    for wheel in (1, 5):
        miniature(wheel)
    exponents()
