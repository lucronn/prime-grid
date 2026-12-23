"""Exact projected shear, signed coefficients, cyclic corner and sparse-output checks."""

from collections import Counter
from itertools import combinations
from math import gcd, lcm
from random import Random

from prime_norm_window_bilateral import R, SMALL, WHEEL
from prime_norm_window_joint import direct, even_root, labels, tag, value


def adjoint():
    stats = Counter()
    for size in (2, 4, 8):
        length = size**2
        for a in range(length):
            for e in range(length):
                hits = Counter()
                for z in range(size):
                    if (e+a*z) % size == 0:
                        hits[(-2*e*z-a*z*z) % length] += 1
                for g in range(length):
                    zero = (a*g-e*e) % length == 0
                    assert hits[g] % 2 == (a % 4 != 0 and zero)
                    stats["triples"] += 1
                    stats["extra without slope"] += zero and a % 4 == 0
                    stats["double root"] += hits[g] == 2
    assert stats["extra without slope"] and stats["double root"]
    print("adjoint", dict(stats))


def subsets(mask):
    part = mask
    while part:
        yield part
        part = (part-1) & mask
    yield 0


def centered():
    stats = Counter()
    rng = Random(257)
    for b, n in ((4, 7), (2, 8)):
        wheel = 5
        q = 3*wheel*128
        h = b*q//(6*wheel)
        length = 2**21
        top = (n-1)//2
        m = q*(b*top+1)
        for dilation in (wheel, wheel*(1+2*m)):
            inverse = pow(dilation, -1, length)
            rank = Counter()
            shifts = []
            for j, delta in labels(0, q, b, n).items():
                offset = top-j
                mask = delta*inverse % length
                if dilation == wheel:
                    assert mask == h*offset*(1+2*m-b*q*offset) % length
                else:
                    assert mask == h*(offset-6*wheel*h*offset**2) % length
                word = 1 | (tag([(0, 0, j)], b, 1) << 1)
                shifts.append((delta, mask, word))
                for k in subsets(mask):
                    rank[k] ^= word
            for delta, mask, _ in shifts:
                x, v = rng.randrange(-6, 7), rng.randrange(-6, 7)
                base = (value(2*x, v)-delta) % length
                raw = Counter()
                exact = 0
                for i in range(-6, 7):
                    for t in range(-6, 7):
                        diff = value(2*i, t)-base
                        raw[inverse*diff % length] ^= 1
                        for gap, _, weight in shifts:
                            if (diff-gap) % length == 0:
                                exact ^= weight
                plus = minus = 0
                for k, word in rank.items():
                    if word:
                        cond = sum(raw[s] for s in subsets(k)) % 2
                        wrong = sum(raw[-s % length] for s in subsets(k)) % 2
                        if cond:
                            plus ^= word
                        if wrong:
                            minus ^= word
                        stats["masks"] += 1
                assert plus == exact
                stats["bad sign"] += minus != exact
                stats["blocks"] += 1
                high, low = divmod(mask, h*h)
                assert low % h == 0
                cube = sum(raw[i+h*h*j] for i in subsets(low)
                           for k in subsets(high) for j in subsets(k)) % 2
                assert cube == sum(raw[i+h*h*high] for i in subsets(low)) % 2
                stats["cubes"] += 1
    assert stats["bad sign"]
    print("centered", dict(stats))


def residual(u):
    return 2*u*u-u+7


def corner(size, u):
    return 15011*size**2-(244*u+403)*size+residual(u)


def local_guards(r, w, n):
    """Inert primes admitting the correct corner after subtracting one period."""
    b = 4 >> w
    choices = []
    for p in SMALL:
        if p % 8 not in (5, 7):
            continue
        size = pow(2, r-w, p)
        rhs = 72*(128*size)**2-8*(8-261*size)**2
        if pow(rhs, (p-1)//2, p) == 1:
            choices.append(p)
    _, left, right = min((p*t, p, t) for p, t in combinations(choices, 2) if p*t > n)
    residue, modulus = 0, 1
    for p in (left, right):
        square = p*p
        size = pow(2, r-w, square)
        step = 3*b*WHEEL*pow(2, r-1428, square) % square
        target = (72*(128*size)**2-8*(8-261*size)**2+12*step) % square
        roots = [u for u in range(p) if ((12*u-732*size-3)**2-target) % p == 0]
        assert len(roots) == 2 and step % p == 0 and step
        for start in roots:
            lift = next(u for u in range(start, square, p)
                        if ((12*u-732*size-3)**2-target) % square == 0)
            initial = (72*(corner(size, lift)-(128*size)**2)+17) % square
            assert initial == 12*step % square
            for offset in range(n):
                test = (initial+12*step*offset) % square
                assert test % p == 0 and (test == 0) == ((offset+1) % p == 0)
        residue += modulus*((lift-residue)*pow(modulus, -1, square) % square)
        modulus *= square
    assert not any((i+1) % (left*right) == 0 for i in range(n))
    print("wheel", r, w, len(choices), (left, right), residue, modulus, 4*n)
    return residue, modulus


def physical():
    a = 49151
    for w, n in enumerate((65535, 65528)):
        assert [i for i in range(n) if i & a == a] == [a]
        high = (-3*WHEEL*a*a) % (1 << 2867)
        assert high.bit_count() == 2175 and a.bit_count() == 15
        _, modulus = local_guards(R, w, n)
        period = lcm(modulus, WHEEL << 1427)
        assert modulus < 1 << 33 and period < 1 << 2861
        if w:
            assert 245 << 1425 < WHEEL*(n-1) < 246 << 1425
        print("bounds", w, R//2-4, modulus.bit_length(), period.bit_length(),
              high.bit_count(), (3*WHEEL*(n-1)**2).bit_length())
        assert lcm(modulus, WHEEL).bit_length() <= 1434
        assert R//2-4-83046000-1434-2 > 760


def low_sections():
    stats = Counter()
    length = 4096
    raw = Counter()
    for j, target in labels(0, 3, 4, 7).items():
        word = 1 | tag([(0, 0, j)], 4, 1) << 1
        for x in range(-11, 12):
            for v in range(-7, 8):
                raw[(value(2*x, v)-target) % length] ^= word
    for depth in range(1, 10):
        period = 1 << depth
        for prefix in range(period):
            u = -even_root(prefix-7, period)//2 % period
            assert residual(u) % period == prefix
            high_order = (3*prefix+depth) % (length//period)
            order = period-1+period*high_order
            wanted = selected = wrong = 0
            for index, word in raw.items():
                rotated = (index+period-1-prefix) % length
                if rotated & order == order:
                    selected ^= word
                if rotated & (order-1) == order-1:
                    wrong ^= word
                if index % period == prefix and (index//period & high_order) == high_order:
                    wanted ^= word
            assert wanted == selected
            stats["prefixes"] += 1
            stats["lower order"] += wrong != wanted
    assert stats["lower order"]
    print("low sections", dict(stats))


def small_corner():
    stats = Counter()
    size = 1 << 29
    for u in range(300, 396, 3):
        target = corner(size, u)
        assert target == value(2*(61*size-u), 1-29*size)
        # Exhaust the near-corner rectangle using the high deficit to solve for v'.
        hits = []
        for i in range(1, 3*u+1):
            for eps in (-1, 1):
                for sign in (-1, 1):
                    v, rem = divmod(244*(u-i)+403+61*eps-58*sign, 522)
                    if rem or not 1 <= v <= u:
                        continue
                    x = eps*(61*size-i)
                    t = sign*(29*size-v)
                    now = value(2*x, t)
                    assert now <= target
                    if now == target:
                        hits.append((i, v, eps, sign))
                    stats["competitors"] += 1
        assert hits == [(u, 1, 1, -1)]
        stats["diagonals"] += 1
    print("corner", dict(stats))


def normalized_corner():
    stats = Counter()
    r = 6000
    for w, n in enumerate((65535, 65528)):
        size = 1 << (r-w)
        length = (128*size)**2
        q = 3*WHEEL << (r-1428)
        m = q*((2 >> w)*n-1)
        assert 64*size < m < 192*size
        start, modulus = local_guards(r, w, n)
        odd = lcm(modulus, WHEEL)
        period = odd << 1427
        origin = start+period
        points = [origin+i*period for i in range(9)]
        assert points[-1] < 1 << (r//2-4)
        for divisor in (1, WHEEL, WHEEL*(1+2*m)):
            inverse = pow(divisor, -1, length)
            scale = 1 if divisor == 1 else WHEEL
            for sign in (-1, 1):
                for shift in (0, -1, -sign*inverse*corner(size, points[4])):
                    groups = {0: [], 1: []}
                    for u in points:
                        index = (shift+sign*inverse*corner(size, u)) % length
                        row, column = divmod(index, size)
                        displacement = sign*(residual(u)-residual(origin))//scale
                        first = (shift+sign*inverse*corner(size, origin)) % size
                        carry = int(column-displacement != first)
                        groups[carry].append((u, row, column))
                    for entries in groups.values():
                        for (u, row, _), (v, _, column) in combinations(entries, 2):
                            recovered = sign*divisor*(row*size+column-shift) % length
                            expected = corner(size, u)+divisor*((residual(v)-residual(u))//scale)
                            assert recovered == expected < length
                            if divisor > WHEEL:
                                assert recovered > 15011*size**2
                            else:
                                assert recovered == corner(size, u)+residual(v)-residual(u)
                            assert (recovered-corner(size, u)) % modulus == 0
                            stats["mixed"] += 1
                    assert max(map(len, groups.values())) >= 5
                    stats["charts"] += 1
        inverse = pow(WHEEL*(1+2*m), -1, size)
        gap = residual(origin+modulus)-residual(origin)
        stats["bad spacing"] += (inverse*gap*WHEEL-gap) % size != 0
        # The larger prefixes need a wider corner than the 6000-bit chart.
        large_r = 7200
        large_size = 1 << (large_r-w)
        large_q = 3*WHEEL << (large_r-1428)
        large_m = large_q*((2 >> w)*n-1)
        guard, square = local_guards(large_r, w, n)
        odd_period = lcm(square, WHEEL)
        for depth in (1, 1427, 2000):
            low = 1 << depth
            step = odd_period << max(1427, depth)
            for prefix in (0, low-1, (low+1)//3):
                for divisor in (1, WHEEL, WHEEL*(1+2*large_m)):
                    scale = 1 if divisor == 1 else WHEEL
                    # Target chart -1 - (F - delta)/divisor.
                    root = -even_root(-divisor*(prefix+1)-7, low)//2 % low
                    u = guard+odd_period*((root-guard)*pow(odd_period, -1, low) % low)+step
                    assert (u-guard) % square == 0 and u+step < 1 << (large_r//2-4)
                    inv = pow(divisor, -1, large_size)
                    col = (-1-inv*corner(large_size, u)) % large_size
                    other = (-1-inv*corner(large_size, u+step)) % large_size
                    assert col % low == other % low == prefix
                    assert (col-other) % large_size == (residual(u+step)-residual(u))//scale
                    stats["prefix pairs"] += 1
    assert stats["bad spacing"] == 2
    print("pullback", dict(stats))


def hash_recovery(numerator):
    stats = Counter()
    rng = Random(20261220)
    for b, n in ((4, 7), (2, 8)):
        for base in [*range(32), 0, 7]:
            targets = labels(base, 3, b, n)
            sites = direct(targets)
            # Offset both signed inputs into nonnegative fields.
            words = {(j+n//2)*64+v+32: (i, v, j) for i, v, j in sites}
            assert len(words) == len(sites) and all(-32 <= v < 32 for _, v, _ in sites)
            recovered = set()
            while len(recovered) < len(words):
                remaining = len(words)-len(recovered)
                threshold = (numerator*remaining+1)//2
                width = (threshold-1).bit_length()
                cells = 1 << width
                if numerator == 3:
                    assert 2*cells*cells <= 9*remaining*(cells-remaining)
                columns = [rng.randrange(1 << width) for _ in range(10)]
                counts = Counter()
                xors = Counter()

                def insert(key, change):
                    bucket = 0
                    for bit, col in enumerate(columns):
                        if key & (1 << bit):
                            bucket ^= col
                    counts[bucket] += change
                    xors[bucket] ^= key

                for key in words:
                    insert(key, 1)
                for key in recovered:
                    insert(key, -1)
                stats["even occupied"] += sum(t > 0 and t % 2 == 0 for t in counts.values())
                stats["cells"] += 1 << width
                stats["subtractions"] += len(recovered)
                stats["rounds"] += 1
                recovered.update(xors[bucket] for bucket, count in counts.items() if count == 1)
                assert recovered <= words.keys()
            for key in recovered:
                i, v, j = words[key]
                c = 9*v-1
                primitive = gcd(3*(2*i+1), c) == 1
                assert primitive == (gcd(72*targets[j]+17, c) == 1)
                stats["primitive"] += primitive
            stats["sites"] += len(sites)
            stats["blocks"] += 1
    assert stats["even occupied"] and stats["subtractions"]
    print("hash", numerator, dict(stats))


if __name__ == "__main__":
    adjoint()
    centered()
    physical()
    low_sections()
    small_corner()
    normalized_corner()
    hash_recovery(4)
    hash_recovery(3)

