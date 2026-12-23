"""Repeated transport words, certified block rejections and exact turn filtering."""

from collections import Counter
from fractions import Fraction as Fr
from itertools import product
from math import ceil, floor, gcd, isqrt, lcm, prod
from random import Random

from flint import fmpz_mat

from prime_norm_half_batch import clip
from prime_norm_half_jump import positive
from prime_norm_half_lottery_euler import LOW, HIGH, EXTRA, log_bounds
from prime_norm_half_lottery_intervals import invert
from prime_norm_half_lottery_lifts import (
    center_step, centered, direct, multiply, progressions, reduce_basis, transport,
)
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_lottery_relabel import unaries
from prime_norm_prefix import H, LOSS
from structure import primes_through
from theta_decode import Field


def signed(matrix):
    entries = tuple(x for row in matrix for x in row)
    return min(entries, tuple(-x for x in entries))


def words():
    rng = Random(163)
    stats = Counter()
    repeated = Counter()
    for bits, rows, spare in product((5, 6, 7), (2, 4), (0, 3)):
        base, span = 2**bits, 4
        size = 2**(3*bits+3)
        stride = (2*rng.randrange(1, 20)+1)*base*2**spare
        axis = range(-base, base)
        v, t = rng.choice(axis), rng.choice(axis)
        middle = first(v, 0)+second(t)
        root = invert(middle, 4*base**2)
        inv = pow(16*root+3, -1, 4*base)
        gradient = (1-6*base)*inv % (4*base)
        slope = stride//base*inv % (4*base)
        basis, _ = reduce_basis([(rows, rows*gradient, 0), (0, 4*base*rows, 0),
                                 (0, slope*rows, span)], None)

        def spatial(b):
            return [(x//rows*base, y//rows*base, h//span) for x, y, h in b]

        points = [centered((e*pow(3, -1, 4*base**2), root, 0), spatial(basis))[0]
                  for e in (0, 1)]
        changes, corrected, residues = [], [], []
        for _ in range(base):
            residues.append(points[0][0] % base)
            after, _, change = transport(basis, points[0], base, span, rows, stats)
            offsets = []
            for e, point in enumerate(points):
                points[e], delta = center_step(point, spatial(basis), spatial(after),
                                                change, e, stats)
                offsets.append(delta)
            changes.append(change)
            corrected.append((tuple(change), *offsets))
            basis = after
        assert len(set(residues)) == base
        repeated["centered"] += base-len(set(corrected))
        repeated["single"] += base-len(set(map(tuple, changes)))
        _, hits = direct([axis, axis], axis, middle-stride*(rows//2), stride, rows, base, size)
        active = {x % base for e, x, _, _, _ in hits if e == 0}
        for x, y, z in zip(residues, residues[1:], residues[2:]):
            stats["endpoint omissions"] += x not in active and y in active and z not in active
        for length in (1, 2, 4, 8, 16):
            keys = []
            for i in range(base-length+1):
                total = changes[i]
                for move in changes[i+1:i+length]:
                    total = multiply(move, total)
                keys.append(signed(total))
            repeated["product", length] += len(keys)-len(set(keys))
        stats["orbits"] += 1
    assert stats["endpoint omissions"]
    print("transport", stats["orbits"], stats["transports"], stats["endpoint omissions"],
          "repeats within orbit", dict(repeated))


def inner(a, b):
    return sum(x*y for x, y in zip(a, b))


def perpendiculars(basis):
    """Exact Gram-Schmidt data and the length inequalities used in the proof."""
    result = []
    for row in basis:
        v = list(map(Fr, row))
        for other, norm in result:
            coefficient = inner(row, other)/norm
            v = [x-coefficient*y for x, y in zip(v, other)]
        length = inner(v, v)
        assert length > 0
        assert not result or result[-1][1] <= 2*length
        result.append((v, length))
    return result


def prepare(coefficients, widths, modulus):
    """Scale the five independent monomials and prepare one congruence lattice."""
    common = gcd(modulus, *coefficients)
    reduced = modulus//common
    if reduced == 1:
        return common, None
    units = [a//common for a in coefficients]
    pivot = next(i for i, a in enumerate(units) if a % 2)
    inverse = pow(units[pivot], -1, reduced)
    scale = lcm(*widths)
    factors = [scale//width for width in widths]
    basis = []
    for i in range(5):
        row = [0]*5
        if i == pivot:
            row[i] = reduced*factors[i]
        else:
            row[i] = factors[i]
            row[pivot] = (-units[i]*inverse % reduced)*factors[pivot]
        basis.append(row)
    matrix = fmpz_mat(basis).lll()
    basis = [list(map(int, row)) for row in matrix.tolist()]
    assert abs(int(matrix.det())) == reduced*prod(factors)
    return common, (basis, perpendiculars(basis), scale, factors, pivot, inverse, reduced)


def distance(prepared, target):
    """Squared normalized length of the returned witness, or None if incompatible."""
    common, data = prepared
    if target % common:
        return None
    if data is None:
        return Fr(0)
    basis, orthogonal, scale, factors, pivot, inverse, modulus = data
    point = [0]*5
    point[pivot] = (target//common*inverse % modulus)*factors[pivot]
    for row, (v, norm) in reversed(list(zip(basis, orthogonal))):
        multiple = floor(inner(point, v)/norm+Fr(1, 2))
        point = [x-multiple*y for x, y in zip(point, row)]
    assert all(x % f == 0 for x, f in zip(point, factors))
    return Fr(inner(point, point), scale**2)


def widths_for(a, b):
    return a, b, a*a, a*b, b*b


def monomials(x, y):
    return x, y, x*(x-1)//2, x*y, y*(y-1)//2


def relaxation():
    stats = Counter()
    witness = None
    for bits, a, b in product((3, 5, 7, 9), (1, 2), (1, 2)):
        modulus = 2**bits
        widths = widths_for(a, b)
        for coefficients in ((0,)*5, (2, 4, 6, 8, 10), (7, -5, 0, -27, 22),
                             (13, 40, -87, 121, -9), (207, -191, 73, 18, 99)):
            prepared = prepare(coefficients, widths, modulus)
            true = {inner(coefficients, monomials(x, y)) % modulus
                    for x, y in product(range(-a, a+1), range(-b, b+1))}
            box = {inner(coefficients, z) % modulus
                   for z in product(*(range(-w, w+1) for w in widths))}
            assert true <= box
            for t in range(modulus):
                sq = distance(prepared, t)
                keep = sq is not None and sq <= 160
                assert keep or t not in box
                stats["tests"] += 1
                stats["reject"] += not keep
                stats["ambiguous"] += keep and t not in true
                stats["relaxation errors"] += t in box and t not in true
                stats["radius errors"] += t in box and sq > 5
                stats["index errors"] += t in true and sq > 5
                if t in true and sq > 5:
                    pair = next((x, y) for x, y in product(range(-a, a+1), range(-b, b+1))
                                if inner(coefficients, monomials(x, y)) % modulus == t)
                    witness = (coefficients, a, b, modulus, t, pair, sq)
    assert stats["relaxation errors"] and stats["reject"]
    print("independent relaxation", dict(stats))
    print("unexpanded radius counterexample", witness)


def gauss(first_vector, second_vector):
    a, b = first_vector, second_vector
    while True:
        if inner(a, a) > inner(b, b):
            a, b = b, a
        norm, dot = inner(a, a), inner(a, b)
        if 2*abs(dot) <= norm:
            return a, b
        q = (2*dot+norm)//(2*norm)
        b = tuple(y-q*x for x, y in zip(a, b))


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def chart(v, e, base, origin, radius):
    """Center the affine lattice. All signed points have norm at most radius/2."""
    t = invert(origin-first(v, e), base)
    modulus = 4*base
    unit = pow(16*t+3, -1, modulus)
    slope = -(12*v+6*e-1+6*base)*unit % modulus
    offset = (origin-first(v, e)-second(t))//base*unit % modulus
    a, b = gauss((1, slope), (0, modulus))
    area = det(a, b)
    assert abs(area) == modulus
    index = tuple(isqrt(4*radius**2//(3*base**2*inner(row, row))) for row in (a, b))
    initial = v, t+base*offset
    n1 = (2*det(initial, b)+base*area)//(2*base*area)
    n2 = (2*det(a, initial)+base*area)//(2*base*area)
    center = tuple(u-base*(n1*x+n2*y) for u, x, y in zip(initial, a, b))
    assert 2*abs(det(center, b)) <= base*abs(area)
    assert 2*abs(det(a, center)) <= base*abs(area)

    def residual(i, j):
        u = center[0]+base*(a[0]*i+b[0]*j)
        z = center[1]+base*(a[1]*i+b[1]*j)
        val, rest = divmod(first(u, e)+second(z)-origin, 4*base**2)
        assert not rest
        return val

    constant = residual(0, 0)
    x, y = residual(1, 0)-constant, residual(0, 1)-constant
    coefficients = (x, y, residual(2, 0)-2*x-constant, residual(1, 1)-x-y-constant,
                    residual(0, 2)-2*y-constant)
    return index, center, a, constant, coefficients


def row(base, end, e, left, right, radius, origin, size, stats, jump=1):
    result = set()

    def descend(v, s):
        stats["nodes"] += 1
        indices, center, a, c, coeff = chart(v, e, s, origin, radius)
        modulus = size//(4*s*s)
        assert modulus >= 1 and modulus & (modulus-1) == 0
        if indices[1] == 0:
            stats["lines"] += 1
            step = (a[0]*s, a[1]*s, 1)
            box = [(left.start, left.stop-1), (right.start, right.stop-1), (-indices[0], indices[0])]
            valid = clip((*center, 0), step, box)
            if not valid:
                return
            # Twice the residual is a polynomial with integral coefficients.
            runs = progressions(coeff[2], 2*coeff[0]-coeff[2], 2*c, (2*modulus).bit_length()-1)
            for start, period in runs:
                low = valid.start+(start-valid.start) % period
                for j in range(low, valid.stop, period):
                    x, t = center[0]+j*step[0], center[1]+j*step[1]
                    turn, rem = divmod(first(x, e)+second(t)-origin, size)
                    assert not rem and (x, t, turn) not in result
                    result.add((x, t, turn))
                    stats["substitutions"] += 1
            return
        assert s < end
        stats["tests"] += 1
        prepared = prepare(coeff, widths_for(*indices), max(1, modulus//16))
        sq = distance(prepared, -c)
        if sq is None or sq > 160:
            stats["rejected"] += 1
            stats["skipped leaves"] += end//s
            return
        stats["split"] += 1
        next_base = min(end, s << jump)
        for child in range(v, next_base, s):
            descend(child, next_base)

    for v in range(base):
        descend(v, base)
    return result


def bitmap(hits, n):
    mask = tag = 0
    field = Field(4)
    for *_, r, i in hits:
        if 0 <= i < n:
            mask ^= 1 << (r*n+i)
            tag ^= field.power(2, r*n+i)
    return mask, tag


def panels(extra_bits, jump):
    stats = Counter()
    rng = Random(163)
    for end, rows, odd in product((32, 64, 128), (2, 4), (1, 3)):
        for planted in (False, True):
            radius = 4*end
            left = [range(-radius//3, radius//3)]*2
            right = range(-radius//4, radius//4+1)
            size = 2**(end.bit_length()*2+8+extra_bits)
            stride = odd*end
            origin = rng.randrange(-size, 2*size)
            if planted:
                v, e, t = rng.choice(left[0]), rng.randrange(2), rng.choice(right)
                origin = first(v, e)+second(t)-stride*rng.randrange(rows)-rng.choice((-1, 0, 2, 5))*size
            _, truth = direct(left, right, origin, stride, rows, end, size)
            found = set()
            for r, e in product(range(rows), range(2)):
                hits = row(4, end, e, left[e], right, radius, origin+stride*r, size, stats, jump)
                found.update((e, v, t, r, i) for v, t, i in hits)
            assert truth == found
            mask, tag = bitmap(found, 3)
            wrong = 0
            for *_, r, i in truth:
                wrong ^= 1 << (r*3+i % 3)
            stats["wrong turns"] += mask != wrong
            stats["off-core"] += sum(not 0 <= i < 3 for *_, i in found)
            assert (mask, tag) == bitmap(truth, 3)
            stats["panels"] += 1
    assert stats["off-core"] and stats["tests"]
    if extra_bits:
        assert stats["rejected"] and stats["substitutions"] and stats["skipped leaves"]
    else:
        assert stats["split"]
    print("signed blocks", extra_bits, jump, dict(stats))


def positive_control():
    stats = Counter()
    size, end, stride, rows, n = 16384, 64, 64, 4, 3
    origin = 2*size+17
    limit = origin+(n-1)*size+(rows-1)*stride
    first_list, second_list = unaries(limit)
    left = []
    for e in (0, 1):
        axis = [v for _, v, branch in first_list if branch == e]
        left.append(range(min(axis), max(axis)+1))
    times = [t for _, t in second_list]
    right = range(min(times), max(times)+1)
    norm = positive(96*limit+31)
    expected, full = Counter(), set()
    for r in range(rows):
        for i in range(n):
            expected[r, i] = norm[96*(origin+stride*r+i*size)+31]
        for e in (0, 1):
            hits = row(4, end, e, left[e], right, 9*end, origin+stride*r, size, stats)
            full.update((e, v, t, r, i) for v, t, i in hits)
    counts = Counter((r, i) for *_, r, i in full if 0 <= i < n)
    assert counts == expected
    stats["core"] += counts.total()
    stats["off-core"] += len(full)-counts.total()
    assert stats["core"] and stats["off-core"]
    print("positive counts", dict(stats))


def larger():
    rng = Random(163)
    stats = Counter()
    for p, j in ((131, 6), (181, 9), (251, 15), (501, 35)):
        s, m = p-j, 3*p-30
        base, size = 2**s, 2**m
        radius = 2**((m+59)//2-20)
        modulus = size//(64*base**2)
        for e, _ in product((0, 1), range(12)):
            v = rng.randrange(-radius//4, radius//4)
            t = rng.randrange(-radius//4, radius//4)
            origin = first(v, e)+second(t)-rng.randrange(10)*size
            index, center, a, c, coeff = chart(v % base, e, base, origin, radius)
            if index[1] == 0:
                stats["line"] += 1
                continue
            assert index[0]*index[1] <= Fr(radius**2, 3*base**3)
            prepared = prepare(coeff, widths_for(*index), modulus)
            sq = distance(prepared, -c)
            assert sq is not None and sq <= 160
            stats["planted"] += 1
            shift = rng.randrange(modulus)
            shifted = chart(v % base, e, base, origin+4*base**2*shift, radius)
            assert shifted == (index, center, a, c-shift, coeff)
            sq = distance(prepared, shift-c)
            stats["rejected"] += sq is None or sq > 160
    assert stats["rejected"] and stats["planted"]
    print("large certificates", dict(stats))


def legal_samples():
    """Plant a core slot while obeying the actual unguarded packet layout."""
    rng = Random(164)
    stats = Counter()
    rows, n, period = 1024, 32767, 2**25-1
    for p in (251, 501):
        m, d = 3*p-30, p+64
        k, b, j = (m+59)//2, d-4, (p-37)//10
        size, unit = 2**m, 2**b
        start = 401408*size+(2**(d-5)-1)//3
        initial = n*size*pow(unit, -1, period) % period
        initial += period*(1-initial % 2)
        base = 2**(p-j)
        cut = (401408+n-1)*size+size//4-1
        count = 2**(m-b-4)
        modulus = size//(64*base**2)
        assert modulus == 2**(p-36+2*j)
        for e, r, turn in product((0, 1), (0, 1, rows-1), (0, 17, n-1)):
            stride = unit*(initial+2*period*rng.randrange(count//2**36))
            target = start+stride*r+turn*size+size//32
            v = isqrt(target//6)
            t = invert(start-first(v, e), unit)
            origin = first(v, e)+second(t)-stride*r-turn*size
            anchor, rem = divmod(origin-start, unit)
            assert not rem and 0 <= anchor < count
            assert (96*origin+31) % 2**(d+1) == 2**d-1
            assert stride % period == n*size % period
            assert max(first(v, e), second(t)) <= cut
            assert (v*v+t*t)*4 < 2**(2*(k-20))
            index, center, a, c, coeff = chart(v % base, e, base, origin+stride*r, 2**(k-20))
            if index[1] == 0:
                stats["lines"] += 1
                continue
            aux = prepare(coeff, widths_for(*index), modulus)
            sq = distance(aux, -c)
            assert sq is not None and sq <= 160
            stats["legal hits"] += 1
            low = 4*base**2//unit
            other = anchor % low+low*rng.randrange(modulus)
            assert 0 <= other < count
            new = chart(v % base, e, base, start+unit*other+stride*r, 2**(k-20))
            assert new == (index, center, a, c-(other-anchor)//low, coeff)
            sq = distance(aux, -new[3])
            stats["rejected alternatives"] += sq is None or sq > 160
    print("legal samples", dict(stats))


def selection():
    stats = Counter()
    for mask in range(1, 256):
        indices = [i for i in range(8) if mask >> i & 1]
        length = len(indices)
        threshold = 256//length*length
        counts = Counter(indices[word % length] for word in range(threshold))
        assert set(counts) == set(indices) and set(counts.values()) == {256//length}
        assert 256-threshold < length
        stats["masks"] += 1
        stats["rank words"] += 256
    for z, bad, value in product(range(10), range(10), (Fr(0), Fr(1, 2))):
        exact = Fr(z, z+bad) if z+bad else value
        assert exact >= value+(1-value)*z*(3-z)/2-Fr(bad, 2)
        stats["payoffs"] += 1
    print("selection", dict(stats))


def line_cost():
    """Check periods for the even residual exponent after removing content."""
    counts = Counter()
    for power, d, b, c in product(range(1, 9), range(10), range(-5, 6), range(-4, 5)):
        a = 7 << (2*d)
        roots = progressions(a, b, c, 2*power)
        assert len(roots) <= 2
        if len(roots) == 2:
            assert power > d
        for start, period in roots:
            assert period >= 2**max(0, power-d+len(roots)-1)
            for j in (start, start-period, start+period):
                assert ((a*j+b)*j+c) % 2**(2*power) == 0
        counts[len(roots)] += 1
    assert ceil(Fr(".644")*1024) == 2*ceil(Fr(".644")*512) == 660
    print("line periods", dict(counts))


def levels(guarded):
    p, b, m = 110_730_937, 110_730_997, H-59
    head = 6_728_062 if guarded else 11_073_090
    bits = 178_011_516 if guarded else m-b-4
    high = bits-(2*p+2-b)
    margin = high+26-10*head
    assert margin >= 27
    assert 27**5 < 3**4*2**18 and 2*(H//2-20-p) == p-11
    assert 2*(p-head)+2 > H//2 and p-head > H//4
    # One row and one branch. Every call on a deeper level has a parent.
    delta, total, calls = 0, Fr(0), 0
    while delta < head:
        after = min(head, 12+2*delta)
        exponent = after-margin-10*delta
        total += Fr(1, 2**min(-exponent, 200))
        delta = after
        calls += 1
    assert total < Fr(1, 2**14)
    power = p-head+11
    print("guarded" if guarded else "unguarded", "high, slack, levels, root power, extra",
          high, margin, calls+1, power, float(total))
    if not guarded:
        assert power == 99_657_858 and power+1 < 99_657_860


def forecast(d):
    rows, n = 1024, 32767
    slots = rows*n
    b, k, m = d-4, H//2, H-59
    start, slope = m-b-4, m-b-40
    assert d % 2 == 1 and start >= d and slope > k+300
    assert start-k-29 > 200 and slope-k-30 > 200
    # Summed cofactor errors enter the separate 2^-126 composite allowance.
    assert start-128-k-29 > 128 and 3*d-H-29 >= 60
    assert 96*401408 > 9*2**22 and 96*(401408+n) < 2**26
    assert 2*(2**25-1)*rows < 2**(start-slope)
    assert 2*(110_730_937-11_073_090)+2 > b
    assert start-(2*110_730_937+2-b) == 110_730_901
    lo, hi = log_bounds(Fr(2))
    assert LOW < 3/(H*hi)-Fr(1, 2**200)
    assert HIGH > 3/((H-34)*lo)+Fr(1, 2**200)
    assert LOW-Fr(1, 2**60) > Fr(1, 2**27)
    assert (Fr(355, 113)**2/9-1)*3/((H-290)*lo)+Fr(1, 2**126) < EXTRA
    period = 2**25-1
    assert period == 31*601*1801
    primes = [p for p in primes_through(1801) if p > 3]
    excess = Fr(0)
    for gap in range(1, rows):
        active = [p for p in primes if (period*gap) % p == 0]
        excess = max(excess, 2**len(active)*prod(Fr(p, p-1) for p in active))
    assert excess < Fr("106.325")
    level = start//2-110
    within = 18*(1+Fr(1, 2**190))*Fr("1.12")/(level*lo)**2
    across = HIGH**2*(1+excess/n)+Fr(1, 2**200)
    mu, extras = slots*LOW, slots*EXTRA
    nu = slots*(n-1)*within+slots*(rows-1)*n*across
    gain = mu-nu/2
    first = gain-extras/2
    assert 0 < first < Fr(1, 2)
    # Markov cap on deeper calls, plus rank rejection on the first nonempty packet.
    net = first+(1-first)*gain-extras/2-LOSS-Fr(1, 2**103)-Fr(1, 2**14)
    parity = (mu-nu-extras)*sum((1-mu+nu)**i for i in range(4))-LOSS
    assert slots*HIGH < Fr(".438") and net > Fr(".52") and parity > Fr(".54")
    squares, linear = 2*(H-d-34)+d-2, 4*(H-d-34)+d
    packed = ceil(Fr(2*(start+slope)+128, 8))
    time = (365-75)*86400-10800-2*squares*Fr(".0066899224")
    time -= Fr(8*slots+26, 1000)
    slow = floor(time-2*linear*Fr(".001")-ceil(Fr(packed*80, 41_524_201)))
    fast = floor(time-ceil(Fr(packed*16, 41_524_201)))
    print("plan", d, start, slope, level, "moments", float(mu), float(nu), float(extras),
          "four parity, two bitmap capped", float(parity), float(net))
    print("squares, linear, bytes, remaining", squares, linear, packed, slow, fast)


def physical():
    p = 110_730_937
    lo, hi = log_bounds(Fr(2))
    lower, upper = log_bounds(Fr(7, 4))
    for power in (p+29, 55_365_645):
        length = ceil(power*hi/(2*lo+lower))
        assert (length-1)*(2*hi+upper) < power*lo
        assert length < 2**26
        print("distinct product cutoff", power, length)
    for guarded in (True, False):
        levels(guarded)
    for d in (110_731_001, H//2-401):
        forecast(d)


if __name__ == "__main__":
    physical()
    words()
    relaxation()
    larger()
    legal_samples()
    selection()
    line_cost()
    panels(0, 1)
    panels(100, 3)
    positive_control()
