"""Check the cost of selecting separate square-coordinate classes in the proof grid."""
from collections import Counter
from math import gcd, isqrt, prod

from flint import arb, ctx, fmpz, nmod_mat

from grid_circle_certified import ANCHOR, BASE, BITS, COUNT, FACTORS, K, N
from grid_record_pixels import LAST, viewer_rows


def local_pairs(p, c):
    """Count points by intersecting the conic with lines through the residue columns."""
    roots = Counter(i*i % p for i in range(p))
    counts = {r: count*roots[(c-r) % p] for r, count in roots.items() if (c-r) % p in roots}
    if p == 120:
        counts = {r: v for r, v in counts.items() if r % 2}
        assert counts == {1: 128}
    else:
        assert fmpz(p).is_prime() and p > 2 and c % p
        sign = (-1)**(p//2)
        endpoints = pow(c, p//2, p) == 1
        assert sum(counts.values()) == p-sign
        assert len(counts) == (p-sign+4*endpoints)//4
        assert max(counts.values()) <= 4
    return counts


def bounds():
    assert BASE == 120*prod(FACTORS[3:]) and ANCHOR % 120 == 17
    tables = [local_pairs(p, ANCHOR) for p in (120, *FACTORS[3:])]
    classes = prod(len(table) for table in tables)
    points = prod(sum(table.values()) for table in tables)
    peak = prod(max(table.values()) for table in tables)
    assert (classes, points, peak) == (960, 47_185_920, 131_072)
    print("Fixed modulus, square classes, point pairs, maximum per class",
          BASE, classes, points, peak)

    normalized_area = arb.pi()/(4*(1-arb(2)**-512))
    boundary_factor = arb.pi()*(1+arb(2).sqrt())*arb(2).sqrt()
    assert boundary_factor < 11
    assert 11*2*points*COUNT < 2**32*BASE
    for name, lo, hi, factors in (
        ("512-bit factors", (BITS-1)*K, BITS*K, K),
        ("single prime", 110_730_937, 110_730_938, 1),
    ):
        # S = mq is tiny relative to the radius. Use only integer bit bounds here.
        assert hi+BASE.bit_length()+512 < N//2
        assert 2*COUNT+(COUNT-1).bit_length()+hi+BASE.bit_length()+1 < N-512
        assert factors < 2**18
        assert (arb(factors)/2**511).exp() < 2
        exponent = lo-2*factors
        assert exponent > 0
        print(name, "full q-only rank exponent", exponent)
        for scope, lifts, shift in (("q", points, 27), ("mq", peak, 18)):
            coefficient = normalized_area*lifts/BASE
            success = COUNT*coefficient/(1 << shift) + arb(2)**-470
            assert success < arb("0.5")
            print(scope, "rank thresholds for 0, 31 bits, success ceiling at threshold",
                  exponent-shift, exponent-shift-31, success)


def binary_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length()-1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def check_mask(factors, m):
    """Direct binary matrix on q columns. Use a separate geometric twist over F_101."""
    q = prod(factors)
    assert gcd(q, m) == 1
    classes = prod(len(local_pairs(p, 1)) for p in factors)
    columns = {}
    for y in range(q):
        columns[y*y % q] = columns.get(y*y % q, 0) | (1 << y)
    rank = binary_rank(columns.get((1-x*x) % q, 0) for x in range(q))
    assert rank == classes

    # Take one x and one y for every admissible square class in one full physical cell.
    # The anchor representation handles the fixed m part of the CRT.
    assert 11_711**2 + 11_836**2 == ANCHOR
    step = m*q
    radius = 32*step
    first = radius**2+(ANCHOR+m*((1-ANCHOR)*pow(m, -1, q) % q)-radius**2) % step
    roots = {x*x % q: x for x in range(q)}
    allowed = sorted(r for r in roots if (1-r) % q in roots)

    def lift(u, anchor):
        r = (anchor + m*((u-anchor)*pow(m, -1, q) % q)) % step
        return 24*step+(r-1) % step+1

    xs = [lift(roots[r], 11_711) for r in allowed]
    ys = [lift(roots[(1-r) % q], 11_836) for r in allowed]
    assert 2*(24*step)**2 > radius**2 and 2*(25*step)**2 < 2*radius**2
    matrix = nmod_mat(classes, classes, 101)
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            t, remainder = divmod(x*x+y*y-first, step)
            assert (remainder == 0) == (i == j)
            if not remainder:
                matrix[i, j] = pow(2, t, 101)
    assert matrix.rank() == rank
    print("q, direct binary rank, geometric minor rank", q, rank, matrix.rank())


def visible(factors):
    """Compute the class occupancy of all primes in one visible progression."""
    q = prod(factors)
    classes = prod(len(local_pairs(p, 1)) for p in factors)
    start = 1+q*(16*pow(q, -1, 120) % 120)
    step = 120*q
    size = (LAST-start)//step+1
    high = start+(size-1)*step
    flags = viewer_rows(f"process.stdout.write(primeProgression({high},{size},{step}).reverse());")
    assert len(flags) == size
    hits = Counter()
    for i, flag in enumerate(flags):
        n = start+step*i
        assert n % 120 == 17 and n % q == 1 and n < q**3
        assert bool(fmpz(n).is_prime()) == bool(flag)
        if flag:
            coordinates = []
            for x in range(1, isqrt(n)+1, 2):
                y = isqrt(n-x*x)
                if y > 0 and x*x+y*y == n:
                    coordinates.append(x)
            assert len(coordinates) == 1
            hits[coordinates[0]**2 % q] += 1
    assert len(hits) <= classes
    retained = 0
    for needed, (_, count) in enumerate(hits.most_common(), 1):
        retained += count
        if 2*retained >= sum(flags):
            break
    print("q, labels, primes, classes, occupied, peak hits, fewest classes for half",
          q, size, sum(flags), classes, len(hits), max(hits.values()), needed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.prec = 160
    ctx.threads = 1
    bounds()
    for parts, fixed in [((23,), BASE), ((29, 31), BASE), ((7, 151), 120), ((1051,), BASE)]:
        check_mask(parts, fixed)
    visible((7, 151))
    visible((1051,))
