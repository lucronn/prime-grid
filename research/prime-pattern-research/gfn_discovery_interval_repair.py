"""Which interval certificates can replace one quarter of a binary square?"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random

from flint import ctx, nmod_poly

from gfn_discovery_parity_check import (
    BLOCK, CELLS, GUARD, Plan, center, mont, nearest, nonsquare, output_limit,
)
from gfn_discovery_parity_grid import VARIABLE
from gfn_discovery_quarter_mask import (
    N, PRIMES, branch_factor, evaluate, first, multiply, norm_adjoint,
    root_of_order, second,
)
from gfn_dither import dot, shift, square, value


MISSING = 1_092_616_193
WIDTH = 512
UNIT = 1024
# Exact necessary centered radius for d=484, from the archived warmup integer.
WARM_RADIUS = 34599617669334799467154412661681683831942918198133938418285031722378308477502990455182435082876572


def roots(q):
    omega = root_of_order(q, 8)
    return tuple(pow(omega, j, q) for j in (1, 3, 5, 7))


def projections(x, q, omitted):
    return tuple(evaluate(x, r, q) for r in roots(q) if r != omitted)


def norm_one(x):
    return sum(map(abs, x))


def pairs_in_box(q, f, g, m):
    """Decide if a pair at spacing 2m can lie anywhere in the guard box."""
    # For a difference 2mP*v use Fv=qz, v=Gz. Each |z_i| <= guard*|F|_1/m.
    cap = int(GUARD*norm_one(f)/m)
    for z in product(range(-cap, cap+1), repeat=4):
        if any(z):
            v = multiply(g, z)
            if m*max(map(abs, v)) <= GUARD*q:
                assert multiply(f, v) == tuple(q*i for i in z)
                return True
    return False


def inward(q, rho, g):
    """Direct signed moves toward the center, including all 16 orthants."""
    sizes = {}
    for z in product((-1, 0, 1), repeat=4):
        if not any(z):
            continue
        v = multiply(g, z)
        signs = tuple(t >= 0 for t in v)
        size = max(map(abs, v))
        if signs not in sizes or size < sizes[signs][0]:
            sizes[signs] = size, v
    assert len(sizes) == 16
    for size, v in sizes.values():
        assert projections(v, q, rho) == (0, 0, 0)
        assert evaluate(v, rho, q) and 2*64*size <= GUARD*q
    return max(size for size, _ in sizes.values())


def inventory():
    ambiguous = Counter()
    direct = Counter()
    ratios = {}
    for q in PRIMES:
        assert q % (N//4) == 1
        for rho in roots(q):
            f = branch_factor(q, rho)
            norm, g = norm_adjoint(f)
            assert norm == q and norm_one(f) <= 385
            size = inward(q, rho, g)
            ratios[q] = max(ratios.get(q, 0), F(2*size, q))
            for bits in (7, 8, 9):
                m = 1 << bits
                ambiguous[bits] += pairs_in_box(q, f, g, m)
                direct[bits] += GUARD*norm_one(f) < m
    assert ambiguous == {7: 256, 8: 20, 9: 0}
    assert direct == {7: 0, 8: 44, 9: 256}
    print("Ambiguous roots, simple reconstruction roots", dict(ambiguous), dict(direct))
    print("Largest inward step / Q", float(max(ratios.values())))
    for plan in first(), second():
        fields = [q for q, *_ in plan.fields]
        assert all(gcd(pow(plan.radix, N, q)+1, q) == 1 for q in fields)
        ratio = max(ratios[q] for q in fields)
        needed = ratio*plan.s*plan.t
        if plan.d == 484:
            assert needed < WARM_RADIUS <= GUARD*plan.s*plan.t
        print("Fixture, sufficient radius / C^2", plan.d, float(needed/plan.radix**2))
    print("Archived warmup necessary radius / C^2", WARM_RADIUS/first().radix**2)


def count_lifts():
    q = min(PRIMES)
    # Missing data range through q values, all distinct in every position.
    for k in (4, 8, 16, 32, 64, 128):
        lifts = q-k*((q+199)//200)
        assert lifts > 0
        print("Branches, guaranteed raw lifts per block, integer bit floor",
              k, lifts, (lifts.bit_length()-1)*(N//k))
    price = 1024*(641+591+1286)
    assert price == 2_578_432
    print("Ideal visits saved, per word", price, price*32/N)
    side = 42*(N//32)
    packed = (2*4+2*3)*(N//32)
    print("Tag layers, two row dots with exchanges, combined deficit",
          side, packed, side+packed-price)
    for full in (137_404_118, 137_338_550):
        print("Full visits, maximum full-step replay fraction at free detection",
              full, price/full)


def toy():
    q = 17
    root = roots(q)[0]
    f = branch_factor(q, root)
    norm, g = norm_adjoint(f)
    assert norm == q
    # Exhaust raw lifts with one full-field product P=1. The interval
    # |c_i| <= 16 is exactly the integer part of the same .995 guard.
    radius = int(GUARD*q)
    assert radius == q-1
    counts = Counter()
    for m in (1, 2, 4, 8):
        # Every possible difference is 2m*v within [-2R,2R] in each slot.
        limit = radius//m
        surviving = [v for v in product(range(-limit, limit+1), repeat=4)
                     if any(v) and projections_at_roots(v, q, root)]
        assert bool(surviving) == pairs_in_box(q, f, g, m)
        counts[m] = len(surviving)

    fibers = Counter()
    kept = [r for r in roots(q) if r != root]
    # Group the signed vectors by parity and their three retained evaluations.
    table = [[tuple(x*pow(r, j, q) % q for r in kept)
              for x in range(-radius, radius+1)] for j in range(4)]
    for words in product(range(2), repeat=4):
        groups = Counter()
        for a, b, c, d in product(*(row[bit::2] for row, bit in zip(table, words))):
            key = ((a[0]+b[0]+c[0]+d[0]) % q, (a[1]+b[1]+c[1]+d[1]) % q,
                   (a[2]+b[2]+c[2]+d[2]) % q)
            groups[key] += 1
        assert len(groups) == q**3
        fibers.update(groups.values())
    assert sum(t*n for t, n in fibers.items()) == (2*radius+1)**4
    assert min(fibers) == q-4 and max(fibers) == q
    assert counts[1] and counts[8] == 0
    # A square at the missing root must be a quadratic residue there.
    actual = {x*x % q for x in range(q)}
    assert len(actual) == 9 and 3 not in actual
    assert projections((0, 0, 0, 0), q, root) == (0, 0, 0)
    inverse = pow(4, -1, q)
    fake = tuple(2*center(3*inverse*pow(root, -j, q)*pow(2, -1, q), q) for j in range(4))
    assert max(map(abs, fake)) <= radius and not any(x % 2 for x in fake)
    assert projections(fake, q, root) == (0, 0, 0) and evaluate(fake, root, q) == 3
    print("Toy difference counts and raw lift histogram", dict(counts), dict(sorted(fibers.items())))


def projections_at_roots(v, q, root):
    """For the small exhaustive control, invert the one remaining evaluation."""
    return all((v[j]*pow(root, j, q) - v[0]) % q == 0 for j in range(1, 4))


def erase(raw, rho, q):
    """Set the missing Y=rho image to zero using the exact inverse four-point map."""
    size = len(raw)//4
    result = [0]*len(raw)
    weights = [pow(rho, -j, q)*pow(4, -1, q) % q for j in range(4)]
    for i in range(size):
        block = raw[i::size]
        erased = evaluate(block, rho, q)
        changed = [(x-w*erased) % q for x, w in zip(block, weights, strict=True)]
        assert evaluate(changed, rho, q) == 0
        assert projections(changed, q, rho) == projections(block, q, rho)
        result[i::size] = changed
    return result


def transport(plan, raw, tags, rho, alternate, stats):
    """Synthesize legal inverse words with only three q-branches retained."""
    partial = erase(raw, rho, MISSING)
    rows = [[] for _ in raw]
    for q, denominator, target, _ in plan.fields:
        source = partial if q == MISSING else raw
        coefficient = target*pow(denominator, -1, q)
        cap = output_limit(q)
        for row, x in zip(rows, source, strict=True):
            w = center(x*coefficient, q)
            other = w-q if w >= 0 else w+q
            if alternate and abs(other) <= cap:
                w = other
                stats["alternate representatives"] += 1
            assert abs(w) <= cap
            row.append(w)
    # Only c mod 512 is passed into the repair. The rest of c is an oracle.
    multipliers = [part//(plan.s//field[0]) for part, field in zip(plan.parts, plan.fields[:5], strict=True)]
    data = []
    for row, tag in zip(rows, tags, strict=True):
        r, p, sent = plan.transport(row, tag & 1, stats)
        low = dot(row[:5], multipliers) % WIDTH
        assert r % WIDTH == low
        data.append((r, low, p, sent))
    return data


def repair_block(f, g, s, missing, differences, factor, check):
    """Reconstruct one four-word block. No access to the erased input."""
    q = MISSING
    packed = [(x + (y << 23)) % (1 << 32) for x, y in zip(s, differences, strict=True)]
    quotient = []
    for word in multiply(f, packed):
        word %= 1 << 32
        w = center(word, 1 << 23)
        y = ((word + (1 << 22)) % (1 << 32)) >> 23
        arg = w + UNIT*y + UNIT*WIDTH//2
        assert abs(arg) < 1 << 31
        quotient.append(y - WIDTH*(arg >> 19))
    direct = multiply(f, differences)
    prediction = multiply(f, s)
    assert all(abs(v) < 1 << 22 for v in prediction)
    assert quotient == [y - WIDTH*nearest(w+UNIT*y, UNIT*WIDTH)
                        for y, w in zip(direct, prediction, strict=True)]
    correction = multiply(g, quotient)
    adjusted = []
    for estimate, v, change in zip(s, missing, correction, strict=True):
        term = (v - (v >> 6) - (v >> 9)) >> 20
        z = (estimate - factor*term + UNIT//2) >> 10
        # The polynomial product and q*z need only their low halves.
        full = change + factor*v + q*z
        y = center(full, 1 << 32)
        if check:
            assert y == full and 2*abs(y) < 3*q
        adjustment = int(y > q//2) - int(y < -(q//2))
        word, level = y-adjustment*q, adjustment-z
        if factor == 3:
            third = center(word*0xAAAAAAAB, 1 << 32)
            extra = -(((third >> 30) + 1) >> 1)
            final = third + extra*((q+(1 << 32))//3)
            if check:
                assert 3*final == word + extra*q and 2*abs(final) < q
            word, level = final, level-extra
        adjusted.append((word, level))
    return adjusted


def reconstruct(plan, data, tags, rho, a, damage=None):
    q = MISSING
    j = plan.fixed.index(q)
    factors = [w//(plan.t//field) for field, w in zip(plan.fixed, plan.cofactors, strict=True)]
    factor = factors[j]
    assert factor in (1, 3)
    f = branch_factor(q, rho)
    norm, g = norm_adjoint(f)
    assert norm == q and norm_one(f) == 251
    n = len(tags)
    width = n//4
    assert plan.s % WIDTH == plan.t % WIDTH == 1
    b = shift([(tag-row[1]) % WIDTH for tag, row in zip(tags, data, strict=True)])
    if damage == "wrap":
        b[0] = -b[0]
    if damage == "tag":
        b[0] ^= 256
    d_low = [(plan.d*row[1]+low) % WIDTH for row, low in zip(data, b, strict=True)]

    weights = [nearest(a*x*BLOCK**2, plan.radix) for x in plan.cofactors]
    hi = [nearest(x, BLOCK) for x in weights]
    reciprocal = nearest(BLOCK**2*plan.radix, a*plan.t)
    images, estimates, differences = [], [], []
    for i, (_, _, p, _) in enumerate(data):
        previous = data[i-1][3]
        if i == 0:
            previous = [-w for w in previous]
        row = [mont(x*center(plan.radix, field) + w, field)
               for x, w, field in zip(p, previous, plan.fixed, strict=True)]
        raw = dot(row, plan.cofactors)
        scaled = (dot(row, hi) >> 24)*reciprocal
        estimate = scaled >> 38
        assert abs(estimate*plan.t - raw*UNIT)*500 < UNIT*plan.t
        images.append(row)
        estimates.append(estimate)
        low = dot(row, factors) % WIDTH
        assert raw % WIDTH == low
        differences.append((d_low[i] - low) % WIDTH)
    levels = [0]*n
    for i in range(width):
        block = images[i::width]
        repaired = repair_block(f, g, estimates[i::width], [v[j] for v in block],
                                differences[i::width], factor, damage is None)
        for offset, (word, level) in enumerate(repaired):
            block[offset][j] = word
            levels[i+offset*width] = level
    return images, levels


def finite_bounds():
    q = MISSING
    assert nonsquare(q) == 3 and q % 3 == 2 and 3*0xAAAAAAAB % (1 << 32) == 1
    lift = F(995087204, 10**9)
    assert 251*(lift+F(1, UNIT)) < WIDTH//2
    slope = abs(1-F(503*q, 512*(1 << 30)))
    assert slope < F(31, 100000)
    radius = lift+F(1, 2)+F(4, UNIT)+3*slope+F(6, 1 << 30)
    assert radius < F(3, 2) and 3*q < 1 << 32
    assert 251*(14*UNIT+2) < 1 << 22
    assert q//2 < 1 << 30 and ((1 << 32)-q//2)//3 > 1 << 30
    print("Bound on centered word before adjustment / q", float(radius))


def verify(plan, raw, tags, draws, rho, a, alternate, stats):
    data = transport(plan, raw, tags, rho, alternate, stats)
    images, levels = reconstruct(plan, data, tags, rho, a)
    coefficients = [row[0] for row in data]
    b = shift([(x-r)//plan.s for x, r in zip(raw, coefficients, strict=True)])
    outputs = []
    weights = [nearest(a*x*BLOCK**2, plan.radix) for x in plan.cofactors]
    whole = nearest(a*plan.t, plan.radix)
    fraction = nearest((a*plan.t-whole*plan.radix)*BLOCK, plan.radix)
    for i, (row, level) in enumerate(zip(images, levels, strict=True)):
        exact = plan.d*coefficients[i]+b[i]
        assert dot(row, plan.cofactors)+level*plan.t == exact
        assert all(abs(v) < q for v, q in zip(row, plan.fixed, strict=True))
        assert abs(level) <= 13
        projection = dot(row, weights)+level*BLOCK*(whole*BLOCK+fraction)
        assert abs(projection*plan.radix - a*exact*BLOCK**2)*65536 < 4*plan.radix*BLOCK**2
        h = (projection+(draws[i] << 32)) >> 48
        outputs.append((exact, row, level, h, exact & 1))
    digits, parity, image = plan.emit(outputs, a, stats)
    modulus = plan.radix**len(raw)+1
    assert value(digits, plan.radix) == a*plan.d*value(raw, plan.radix) % modulus
    assert parity == [d & 1 for d in digits]
    for row, (q, _, _, scale) in zip(image, plan.fields, strict=True):
        assert all(abs(x) < q for x in row)
        assert all((w-d*scale) % q == 0 for w, d in zip(row, digits, strict=True))
    stats["updates"] += 1
    stats["recovered words"] += len(raw)
    if not alternate and a == 1:
        for damage in ("wrap", "tag"):
            result = reconstruct(plan, data, tags, rho, a, damage)
            changed = result != (images, levels)
            assert changed == (damage == "tag" or 2*b[0] % WIDTH != 0)
            stats["wrong "+damage] += changed


def auxiliary_tags(x, rng, stats):
    """Use only the input bytes and a single odd-field polynomial square."""
    q = 469_762_049
    n = len(x)
    recoded = [b - 256*(rng.randrange(256) < b) for b in x]
    poly = nmod_poly(recoded, q)
    del recoded
    result = poly*poly
    for i in range(n):
        bit = 0 if i & 1 else (x[i//2] ^ x[i//2+n//2]) & 1
        low, high = int(result[i]), int(result[i+n])
        residue = (low-high) % q
        tag = (residue - q*((residue ^ bit) & 1)) % WIDTH
        wrong = (low+high) % q
        stats["positive wrap"] += (wrong - q*((wrong ^ bit) & 1)) % WIDTH != tag
        stats["missing parity"] += residue % WIDTH != tag
        yield tag


def physical_tags():
    x = bytearray((i+101) % 256 for i in range(256))*(N//256)
    x[0] += 73
    x[-1] -= 3
    stats = Counter()
    corrections = {0: 73**2, N-2: -9, N-1: -6*73}
    tags = auxiliary_tags(x, Random(20261223018), stats)
    for i, tag in enumerate(tags):
        prefix = (i+1)*101*(101+i)+(i-1)*i*(i+1)//6
        linear = 146*(101+i) + (6*(102+i) if i < N-1 else -6*101)
        assert tag == (2*prefix + linear + corrections.get(i, 0)) % WIDTH
        stats["correct"] += 1
    assert stats["correct"] == N and min(stats.values()) > 0
    print("Full-length synthetic tags", dict(stats))


def connected(plan):
    rng = Random(20261223017 + plan.d)
    recoding = Random(20261223018 + plan.d)
    stats = Counter()
    for n in (8, 32, 64):
        bound = int(GUARD*plan.s*plan.t)
        edges = [bound, -bound, bound-1, 1-bound, 0, 1, -1, bound//2]
        endpoints = edges*(n//8)
        raw_cases = [(endpoints, [x % WIDTH for x in endpoints])]
        for _ in range(4):
            x = [rng.randint(-plan.radix, plan.radix) for _ in range(n)]
            c = square(x)
            assert max(map(abs, c)) < bound
            modulus = plan.radix**n + 1
            assert value(c, plan.radix) == value(x, plan.radix)**2 % modulus
            tags = list(auxiliary_tags(bytes(t % 256 for t in x), recoding, stats))
            assert tags == [word % WIDTH for word in c]
            raw_cases.append((c, tags))
        for raw, tags in raw_cases:
            draws = [4, 65532]+[8*rng.randrange(8192)+4 for _ in range(n-2)]
            for rho, a, alternate in product(roots(MISSING), (1, 3), (True, False)):
                verify(plan, raw, tags, draws, rho, a, alternate, stats)
    assert stats["updates"] == 240 and stats["recovered words"] == 8320
    assert stats["wrong tag"] == 60 and stats["wrong wrap"] > 0
    assert stats["alternate representatives"] > 0
    print("Repair", plan.d, dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    ctx.threads = 1
    inventory()
    count_lifts()
    toy()
    finite_bounds()
    connected(first())
    connected(second())
    pool = sorted(VARIABLE)
    for d, indices in CELLS.items():
        connected(Plan([pool[i] for i in indices], list(PRIMES[:6]), d, Counter()))
    physical_tags()
