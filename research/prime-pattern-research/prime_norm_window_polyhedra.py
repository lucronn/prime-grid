"""Small exact controls for parity projections of the signed norm."""
from collections import Counter
from cmath import exp
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd, log, pi
from random import Random


def triangular(x):
    return x * (x - 1) // 2


def first(x):
    return 2 * x * x + x


def second(x):
    return 24 * x * x + 9 * x


def plus(p, q):
    return tuple(a + b for a, b in zip(p, q, strict=True))


def multiply(left, right):
    result = set()
    for p, q in product(left, right):
        result.symmetric_difference_update([plus(p, q)])
    return result


def check_graph():
    rng = Random(226)
    points = [(x, y, triangular(x), x * y, triangular(y))
              for x, y in product(range(-5, 6), range(-4, 5))]
    sums = {plus(p, q) for p, q in combinations_with_replacement(points, 2)}
    assert len(sums) == comb(len(points) + 1, 2)
    midpoints = 0
    for p, q in combinations(points, 2):
        total = plus(p, q)
        if not any(c % 2 for c in total):
            assert tuple(c // 2 for c in total) not in points
            midpoints += 1
    assert 2 * midpoints * 32 >= len(points) * (len(points) - 32)
    # Convex hull of (0,0,0), (4,6,0), (2,3,1).
    fiber = Counter((x, y) for x, y, z in product(range(5), range(7), range(2))
                    if 2 * y == 3 * x and 2 * z <= min(x, 4 - x))
    assert fiber == {(0, 0): 1, (2, 3): 2, (4, 6): 1}
    tests = 0
    for graph in [points, [(x, triangular(x)) for x in range(-14, 15)]]:
        for size in range(1, 16):
            denominator = set()
            while len(denominator) < size:
                denominator.add(tuple(rng.randint(-5, 5) for _ in graph[0]))
            support = multiply(graph, denominator)
            assert len(support) >= max(len(graph), size * (len(graph) - size + 1))
            tests += 1
    # Projection to a horizontal interval loses the exposed vertices.
    assert multiply({(x,) for x in range(17)}, {(0,), (1,)}) == {(0,), (17,)}
    print("graph", len(points), "pair sums", len(sums), "midpoints", midpoints,
          "products", tests, "even midpoint witnesses", fiber[2, 3])


def stencil(steps, multiplicity):
    result = {(0, 0): 1}
    for h in steps:
        for _ in range(multiplicity):
            updated = Counter(result)
            for p, count in result.items():
                updated[plus(p, h)] -= count
            result = {p: a for p, a in updated.items() if a}
    return result


def check_chambers():
    tests = Counter()
    for a, b in product(range(1, 6), repeat=2):
        # z,w >= 0, a*z+b*w <= c; a redundant bound doubles the last row.
        values = [0] * 200
        for z in range(200 // a + 1):
            for w in range(200 // b + 1):
                c = a * z + b * w
                if c < len(values):
                    values[c] += 1
        for c in range(1, len(values)):
            values[c] += values[c - 1]

        for slope in [-3, 0, 2]:
            # c(x,y) = slope*x + 2*y + constant.
            def jump(p):
                return slope * p[0] + 2 * p[1]

            for x in [-2, 1, 4]:
                def below(p):
                    return (10 * x - 4) * p[0] - 10 * p[1] > 0

                for kind in ["vertical", "short", "wrong period"]:
                    steps = []
                    for modulus in (1, a, b):
                        if kind == "short":
                            pool = [p for p in product(range(-5, 6), repeat=2)
                                    if below(p) and jump(p) % modulus == 0]
                            h = min(pool, key=lambda p: (sum(abs(t) for t in p), p))
                        else:
                            period = modulus // gcd(2, modulus)
                            h = (0, -1 if kind == "wrong period" else -period)
                        steps.append(h)
                    op = stencil(steps, 3)
                    assert op[0, 0] == 1
                    assert all(triangular(x) + v < triangular(x + u)
                               for u, v in op if u or v)
                    jumps = [jump(p) for p in op]
                    for start in [-98, 0, 1, 5, 68]:
                        def count(p):
                            rhs = start + jump(p)
                            return values[rhs] if rhs >= 0 else 0

                        total = sum(coef * count(p) for p, coef in op.items())
                        if min(jumps) + start < 0 <= max(jumps) + start:
                            tests["wall failures"] += bool(total % 2)
                        elif kind == "wrong period":
                            tests["bad period failures"] += bool(total % 2)
                        else:
                            assert total == 0
                            tests[kind] += 1
    assert tests["wall failures"] and tests["bad period failures"]
    print("chambers", dict(tests))


def check_cones():
    rays = list(product(range(1, 5), range(-4, 5)))
    pairs = 0
    for (p, q), (u, v) in product(rays, repeat=2):
        delta = p * v - u * q
        if not delta:
            continue
        total = set()
        for a, b, length, offset in [(p, q, u, max(delta, 0)),
                                     (u, v, p, max(-delta, 0))]:
            segment = {(i * a, i * b + offset) for i in range(length)}
            total ^= multiply(segment, {(0, 0), (a, b)})
        assert total == {(0, 0), (0, abs(delta))}
        pairs += 1
    rng = Random(662)
    counts = Counter()
    for _ in range(140):
        raw = [rng.choice(rays + [(0, 1), (0, 3)]) for _ in range(rng.randint(1, 5))]
        raw = [(-p, -q) if rng.getrandbits(1) else (p, q) for p, q in raw]
        origin = (0, 0)
        oriented = []
        for p, q in raw:
            if p < 0 or p == 0 and q < 0:
                p, q = -p, -q
                origin = plus(origin, (p, q))
                counts["reversed"] += 1
            oriented.append((p, q))
        nonvertical = [(p, q) for p, q in oriented if p]
        if not nonvertical:
            continue
        vertical = [q for p, q in oriented if not p]
        counts["vertical"] += len(vertical)
        dets = [abs(p * v - q * u) for (p, q), (u, v) in combinations(nonvertical, 2)]
        shifts = [delta for delta in dets if delta]
        counts["parallel pairs"] += dets.count(0)
        degree = sum(vertical + shifts)
        largest = max(vertical + shifts + [0])
        # Vertical denominators are canceled identically. Expand through X^12.
        poly = {(0, 0)}
        for p, q in nonvertical:
            segment = [(i * p, i * q) for i in range(12 // p + 1)]
            poly = {z for z in multiply(poly, segment) if z[0] <= 12}
        for shift in shifts:
            poly = multiply(poly, {(0, 0), (0, shift)})
        for x, y in multiply([origin], poly):
            u, v = x - origin[0], y - origin[1]
            radius = degree + 2 * len(raw) * largest
            assert any(abs(p * v - q * u) <= p * radius for p, q in nonvertical)
            counts["strip sites"] += 1
    for v in range(5, 32, 2):
        fiber = {i * v for i in range(v + 1)}
        y = triangular(v)
        assert y in fiber and y - 1 not in fiber and y - v in fiber
        counts["missed periods"] += 1
    # Three factors with determinants 1,1,D. Large interior square wave.
    large = 1 << 24
    p = (large - 1) // 3
    survivors = 0
    for i in range(128):
        x = i + 5000 * large + large // 6
        ys = [triangular(i) + 256 - shift for shift in range(0, 256, 2)]
        assert min(ys) >= 0 and x >= p * max(ys)
        survivors += sum(1 + (x - p * y) // large for y in ys) % 2
    assert survivors == 128
    print("pair identities", pairs, dict(counts), "square-wave survivors", survivors)


def expand(bits, periods, limit):
    mask = (1 << limit) - 1
    bits &= mask
    for step in periods:
        while step < limit:
            bits ^= (bits << step) & mask
            step *= 2
    return bits


def divide_binomial(bits, step):
    quotient = 0
    while bits:
        pos = bits.bit_length() - 1 - step
        assert pos >= 0
        quotient ^= 1 << pos
        bits ^= (1 << pos) | (1 << (pos + step))
    return quotient


def order(step):
    return (step & -step).bit_length() - 1


def check_gap_reduction():
    rng = Random(1266)
    tests = Counter()
    for wheel in (1, 3, 15):
        odds = [i for i in range(1, wheel + 1, 2) if wheel % i == 0]
        for d in range(1, 5):
            e = (d - 1).bit_length()
            cuts = [1 + 2 * j for j in range(d + 1)]
            shifts = [wheel << (s + e) for s in cuts[:-1]]
            for factors in range(d + 1):
                for trial in range(12):
                    steps = [rng.choice(odds) << rng.randrange(11) for _ in range(factors)]
                    if trial == 0:
                        steps = [wheel] * factors
                    if trial == 1 and factors > 1:
                        steps[:2] = [1, wheel << 12]
                    offset = rng.randrange(-500, 500)
                    signed = [-p if rng.getrandbits(1) else p for p in steps]
                    origin = offset - sum(p for p in signed if p < 0)
                    limit = 1024
                    # Direct ascending DP, no use of a dyadic geometric series.
                    direct = [1] + [0] * (limit - 1)
                    for p in signed:
                        for i in range(abs(p), limit):
                            direct[i] ^= direct[i - abs(p)]
                    for shift in shifts:
                        for i in reversed(range(shift, limit)):
                            direct[i] ^= direct[i - shift]
                    rest = shifts.copy()
                    numerator = 1
                    highs = steps
                    h = cuts[0]
                    if any(order(p) < h for p in steps):
                        j = next(j for j in range(d)
                                 if all(not cuts[j] <= order(p) < cuts[j + 1] for p in steps))
                        h = cuts[j + 1]
                        numerator ^= 1 << rest.pop(j)
                        highs = []
                        for p in steps:
                            if order(p) < cuts[j]:
                                numerator = divide_binomial(numerator, p)
                            else:
                                highs.append(p)
                        tests["mixed"] += bool(highs)
                        tests["all low"] += not highs
                    else:
                        tests["all high"] += 1
                    assert all(p % (1 << h) == 0 for p in highs)
                    reduced = expand(numerator, highs, limit)
                    width = numerator.bit_length() - 1
                    starts = [origin]
                    for shift in rest:
                        reduced ^= reduced << shift
                        starts += [x + shift for x in starts]
                    assert reduced % (1 << limit) == sum(v << i for i, v in enumerate(direct))
                    for i, bit in enumerate(direct):
                        if bit:
                            assert any((origin + i - x) % (1 << h) <= width for x in starts)
                            tests["sites"] += 1
                    tests["terms"] += 1
    # 1+z^3 does not divide 1+z^8. A cyclic fold aliases exponents 16 apart.
    assert expand((1 << 8) + 1, [3], 48) >> 40
    assert first(16) % 16 == first(0) and first(16) != first(0)
    assert all(tests.values())
    print("scalar reduction", dict(tests))


def check_scalar_bounds():
    tests = Counter()
    for m in range(5, 11):
        n = 1 << m
        for function in (first, second):
            values = [function(x) for x in range(-n // 2, n // 2)]
            assert len({y % n for y in values}) == n
            tail = values[3 * n // 4:]
            assert all(b - a >= n for a, b in zip(tail, tail[1:]))
            for loss in range(1, m // 2 + 1):
                for h in range(2 * loss, 2 * m + 1):
                    modulus = 1 << h
                    width = 1 << (h - 2 * loss)
                    # Circular sliding interval, including a wrap at zero.
                    residues = sorted(y % modulus for y in tail)
                    doubled = residues + [y + modulus for y in residues]
                    right = 0
                    for left, lo in enumerate(residues):
                        while right < len(doubled) and doubled[right] <= lo + width:
                            right += 1
                        count = right - left
                        if h <= m + loss:
                            assert count <= (width + 1) * max(1, n // modulus)
                        else:
                            assert count <= (9 * n * n // modulus + 2) * (width // n + 1)
                        assert count * (1 << loss) <= 22 * n
                        tests["intervals"] += 1
                    tests["low" if h <= m else "middle" if h <= m + loss else "high"] += 1
            shifts = [3, 12, 48, 192]
            translated = set(values)
            displacements = {0}
            for shift in shifts:
                translated ^= {y + shift for y in translated}
                displacements |= {w + shift for w in displacements}
            touched = set()
            for w in displacements - {0}:
                # Reconstruct each collision from the signed divisors of w.
                pairs = {(x, y) for x in range(-n // 2, n // 2)
                         for diff in range(1, w + 1) if w % diff == 0
                         for y in (x - diff, x + diff)
                         if -n // 2 <= y < n // 2 and function(x) - function(y) == w}
                hits = set(values) & {y + w for y in values}
                assert {function(x) for x, y in pairs} == hits
                touched.update(hits)
                tests["collisions"] += len(hits)
            assert set(tail) - touched <= translated
            tests["isolated"] += len(set(tail) - touched)
    assert all(tests.values())
    print("scalar bounds", dict(tests))


def check_norm():
    tests = Counter()
    for size in (8, 16, 32, 64):
        rs = range(-size // 2, size // 2)
        ts = range(-size // 4, size // 4)
        series = sum(1 << first(x) for x in rs)
        convolution = 0
        for t in ts:
            convolution ^= series << second(t)
        direct = Counter((4 * (4 * r + 1) ** 2 + 3 * (16 * t + 3) ** 2 - 31) // 32
                         for r, t in product(rs, ts))
        assert sum(1 << y for y, count in direct.items() if count % 2) == convolution
        for anchor, period in product(range(37), (8, 15, 32, 75)):
            bitmap = sum(((convolution >> (anchor + period * j)) & 1) << j for j in range(16))
            expected = [j for j in range(16) if direct[anchor + period * j] % 2]
            assert bitmap == sum(1 << j for j in expected)
            assert not bitmap or order(bitmap) == expected[0]
            tests["nonempty" if bitmap else "empty"] += 1
            tests["readouts"] += 16
    print("norm", dict(tests))


def check_binary_projection():
    tests = Counter()
    for m in range(2, 7):
        n = 1 << m
        for x in range(n):
            for q in range(n // 2):
                if x - 2 * q not in (0, 1):
                    continue
                factor = 2 * x - 2 * q - 1
                lower, upper = -1, 2 * n
                total = 0
                for j in range(m - 1):
                    bit = (q >> j) % 2
                    lo = max(lower * bit, factor - upper * (1 - bit))
                    hi = min(upper * bit, factor - lower * (1 - bit))
                    assert lo == hi == bit * factor
                    tests["missing facet"] += int(upper * bit > lo)
                    total += lo << j
                assert total == triangular(x)
                signed = x - n // 2
                assert total - (n // 2) * x + triangular(-n // 2) == triangular(signed)
                tests["unique"] += 1
    assert tests["unique"] == sum(1 << m for m in range(2, 7))
    assert tests["missing facet"]
    print("positive projection", dict(tests))


def rotate(bits, shift, modulus):
    shift %= modulus
    return ((bits << shift) | (bits >> (modulus - shift))) & ((1 << modulus) - 1)


def check_folds():
    rng = Random(672)
    tests = Counter()
    for d in range(1, 5):
        e = (d - 1).bit_length()
        cuts = [1 + 2 * j for j in range(d + 1)]
        for trial in range(90):
            dyadic = cuts[-2] + (1, e + 1, e + 3)[trial % 3]
            modulus = 3 << dyadic
            steps = [rng.choice([1, 3]) << rng.randrange(cuts[-1] + 2) for _ in range(d)]
            if trial < 5:
                steps = [1 << (2 * j) for j in range(d)]
            options = [1, 2, 5, 11, 19]
            if trial < 5 or modulus < 100:
                options += [modulus, 2 * modulus + 1]
            lengths = [rng.choice(options) for _ in steps]
            signs = [rng.choice([1, -1]) for _ in steps]
            offset = rng.randrange(-modulus, modulus)
            direct = 1 << (offset % modulus)
            for p, length, sign in zip(steps, lengths, signs, strict=True):
                current = direct
                direct = 0
                for i in range(length):
                    direct ^= rotate(current, sign * p * i, modulus)
                if sign < 0:
                    offset -= (length - 1) * p
            # Also try an annihilator with a separate factor for each odd part.
            for palette in [(3,), (1, 3)]:
                shifts = [(s, v, v << (s + e)) for s in cuts[:-1] for v in palette]
                lhs = direct
                for _, _, shift in shifts:
                    lhs ^= rotate(lhs, shift, modulus)
                rhs = 1 << (offset % modulus)
                cut = 0
                if any(order(p) < cuts[0] for p in steps):
                    j = next(j for j in range(d)
                             if all(not cuts[j] <= order(p) < cuts[j + 1] for p in steps))
                    cut = cuts[j]
                    if cuts[j + 1] > dyadic:
                        assert all(order(p) < cut for p in steps)
                        tests["last gap"] += 1
                for s, v, shift in shifts:
                    numerator = 1 | (1 << shift)
                    spent = False
                    if s == cut:
                        for p in steps:
                            if order(p) < s and (len(palette) == 1 or p >> order(p) == v):
                                numerator = divide_binomial(numerator, p)
                                spent = True
                    if spent:
                        assert numerator.bit_count() <= (shift // v if len(palette) > 1 else shift)
                    current = rhs
                    rhs = 0
                    while numerator:
                        pos = order(numerator)
                        rhs ^= rotate(current, pos, modulus)
                        numerator ^= 1 << pos
                for p, length in zip(steps, lengths, strict=True):
                    if order(p) < cut:
                        rhs ^= rotate(rhs, p * length, modulus)
                    else:
                        current = rhs
                        rhs = 0
                        for i in range(length):
                            rhs ^= rotate(current, p * i, modulus)
                assert lhs == rhs
                tests["equal"] += 1
                tests["nonzero"] += bool(lhs)
                tests["zero shift"] += any(shift % modulus == 0 for _, _, shift in shifts)
    for n in (16, 32, 64):
        pairs = Counter(first(x) + second(y) for x in range(-n // 2, n // 2)
                        for y in range(-n // 4, n // 4))
        for modulus in (n, 3 * n, 16 * n * n):
            folded = 0
            for y, multiplicity in pairs.items():
                folded ^= (multiplicity % 2) << (y % modulus)
            wrong = sum((folded >> i & 1) != pairs[i] % 2 for i in range(n))
            if modulus > max(pairs):
                assert not wrong
                tests["padded"] += n
            else:
                tests["wrong aliases"] += wrong
    assert all(tests.values())
    print("cyclic products", dict(tests))


def palette_depth(m, d, colors):
    e = (d - 1).bit_length()
    # The final cut is affine in the initial gap.
    scale, adjustment = 1, 0
    for _ in range(d):
        scale = colors * scale + 1
        adjustment = colors * (adjustment + e)
    loss = (m - adjustment) // scale
    if loss > 0:
        cut = loss
        for _ in range(d):
            assert colors.bit_length() + cut + e < 277041423
            cut = colors * (cut + e) + loss
        assert cut <= m
    return loss


def check_weighted_counts():
    tests = Counter()
    for function, wheel, h in product((first, second), (3, 5, 15), range(2, 7)):
        modulus = 1 << h
        roots = [exp(2j * pi * t / modulus) for t in range(modulus)]
        values = [function(2 + wheel * x) % modulus for x in range(modulus)]
        assert len(set(values)) == modulus
        frequencies = range(modulus)
        for u in frequencies:
            for v in frequencies:
                total = sum(roots[(u * y + v * x) % modulus] for x, y in enumerate(values))
                upper = 16 * gcd(u, modulus) * modulus
                assert abs(total) ** 2 <= upper + 1e-6
                tests["complete"] += 1
        for start, count, width in product(range(3), [1, modulus // 2, modulus + 1],
                                            [1, modulus // 4, modulus // 2]):
            ys = [values[x % modulus] for x in range(start, start + count)]
            for lo in frequencies:
                actual = sum((y - lo) % modulus < width for y in ys)
                error = abs(actual - count * width / modulus)
                assert error <= 16 * (2 + log(modulus)) ** 2 * modulus**0.5
                tests["intervals"] += 1
                tests["incomplete bias"] += error != 0
    for p, exponent in [(3, 1), (5, 1), (7, 1), (5, 2), (11, 2), (17, 2)]:
        modulus = p**exponent
        for f, g in [(first, second), (second, first)]:
            roots = Counter(g(y) % modulus for y in range(modulus))
            for target in range(modulus):
                if (32 * target + 31) % p == 0:
                    continue
                masses = [roots[(target - f(x)) % modulus] for x in range(modulus)]
                if p > 3:
                    assert sum(masses) <= modulus + modulus // p
                    assert sum(a * a for a in masses) <= 2 * (modulus + modulus // p) * exponent
                else:
                    assert sum(masses) <= 2 * modulus
                tests["singular"] += max(masses) > 2 and p > 3
                tests["local"] += 1
    # Each matched pair chooses exactly one low word; no prime model.
    for f, g in [(first, second), (second, first)]:
        for wheel in (5, 15, 25, 35):
            period = 4 * wheel
            modulus = 16 * period
            target = 0
            roots = Counter(g(y) % wheel for y in range(wheel))
            xs = range(-128, 128)
            ys = range(-64, 64)
            weights = {x: roots[(target - f(x)) % wheel] for x in xs}
            selected = sorted(xs, key=weights.get, reverse=True)[:32]
            pairs = [(x, y) for x, y in product(selected, ys)
                     if (f(x) + g(y) - target) % period == 0]
            histogram = Counter((f(x) + g(y) - target) // period % 16 for x, y in pairs)
            assert len(pairs) <= ((len(ys) + period - 1) // period) * sum(weights[x] for x in selected)
            brute = Counter((f(x) + g(y)) % modulus for x, y in product(selected, ys))
            assert all(histogram[a] == brute[(target + a * period) % modulus] for a in range(16))
            tests["bad uniform"] += len(xs) * sum(weights[x] for x in selected) > len(selected) * sum(weights.values())
            tests["word masses"] += 16
    assert all(tests.values())
    print("weighted", dict(tests))


def physical():
    k = 166096420
    omega = k - 461 - 110944625
    for bits in (omega, 0):
        for d in (1, 2, 3, 4, 5, 6, 7, 64, 1024):
            m = k - 19
            e = (d - 1).bit_length()
            loss = (2 * m - d * (bits + e)) // (2 * d + 1)
            if loss >= 1:
                assert loss + d * (bits + e + 2 * loss) <= 2 * m
                assert m >= 2 * d + 32
                print("odd bits", bits, "factors", d, "gap", loss, "log2 M >", loss - d - 7)
                if bits == omega:
                    for size in (k - 19, k - 18):
                        last = loss + (d - 1) * (bits + e + 2 * loss)
                        assert last + e < k + 378 + 110944625
                        assert 2 * size - (2 * k - 85) <= 49
                        assert 2 * size - 2 * loss + 1 < 2 * k - 85
                        assert size >= 2 * (d + 70)
                    print("last cut", last, "cyclic log2 M >", loss - 2 * d - 7)
            else:
                print("odd bits", bits, "factors", d, "no bound")
    for colors, d in [(1, 1024), (2, 16), (2, 19), (4, 9), (4, 10), (8, 6)]:
        loss = palette_depth(k - 19, d, colors)
        assert k - 19 > 2 * (colors * d + 70)
        print("palette", colors, "factors", d, "gap", loss,
              "cyclic log2 M >=", loss - (colors + 1) * d - 3)
    for m in (k - 19, k - 18):
        loss = 98829
        assert m > 3 * (omega + loss) + 132
        assert omega + 6 + 13 + 55 + m // 2 + 1 < m - loss
        assert 16 * (2 + 2 * m * log(2)) ** 2 < 2**60
        assert (1 << 18) + omega // 18 + 7 < 3330000
        assert (k - 18) + (k - 19) - (2 * k - 85) == 48
        print("weighted margin", m - 3 * (omega + loss) - 132)
        per_term = 62 + 2 * 6
        weighted_exponent = 1 + 67 + per_term - loss
        assert weighted_exponent + 53 < -98000
        print("weighted log2 fraction <", weighted_exponent,
              "log2 hit probability <", weighted_exponent + 53)
    assert 320 * 10**9 * 8 * 365 * 86400 < 2**67


if __name__ == "__main__":
    check_graph()
    check_chambers()
    check_cones()
    check_gap_reduction()
    check_scalar_bounds()
    check_norm()
    check_binary_projection()
    check_folds()
    check_weighted_counts()
    physical()
