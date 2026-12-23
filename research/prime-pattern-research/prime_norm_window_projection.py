"""Exact miniature checks for direct signed-norm coefficient projections."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd
from random import Random

from prime_norm_half_jump import first, rank, second
from prime_norm_hidden_window import menu_bound
from prime_norm_window_polyhedra import divide_binomial, order


def multiply(a, b, stop):
    answer = 0
    while b:
        i = order(b)
        if i >= stop:
            break
        answer ^= a << i
        b ^= 1 << i
    return answer & ((1 << stop) - 1)


def section(series, stride, residue, stop):
    return sum(((series >> i) & 1) << j
               for j, i in enumerate(range(residue, stop, stride)))


def projection_checks():
    tests = Counter()
    rng = Random(227)
    for n in (8, 16, 32):
        for f, g in [(first, second), (second, first)]:
            u = sum(1 << f(x) for x in range(-n // 2, n // 2))
            v = sum(1 << g(x) for x in range(-n // 2, n // 2))
            for stride, base, slots in product([n, 3 * n], [1, 13, 37], [4, 8]):
                targets = [base + stride * i for i in range(slots)]
                stop = targets[-1] + 1
                rows = [0] * slots
                columns = [0] * stop
                for j, target in enumerate(targets):
                    for x in range(-n // 2, n // 2):
                        pos = target - g(x)
                        if pos >= 0:
                            rows[j] ^= 1 << pos
                            columns[pos] ^= 1 << j
                assert rank(rows) == rank(columns) == slots
                assert all(c.bit_count() <= 1 for c in columns)
                assert [columns[i] for i in targets] == [1 << j for j in range(slots)]
                assert sum(r.bit_count() for r in rows) == sum(bool(c) for c in columns)
                tests["kernel dimension"] += stop - slots
                for answer in range(1 << slots):
                    trial = sum(1 << pos for j, pos in enumerate(targets) if answer >> j & 1)
                    assert section(multiply(trial, v, stop), stride, base, stop) == answer
                    tests["interpolations"] += 1
                original = multiply(u, v, stop)
                # Unit division eliminates the even section through the cutoff.
                reduced = u & ((1 << stop) - 1)
                for i in range(0, stop, 2):
                    if (reduced >> i) & 1:
                        reduced ^= v << i
                assert section(reduced, 2, 0, stop) == 0
                new = multiply(reduced, v, stop)
                assert section(new ^ original, 2, 1, stop) == 0
                assert section(new ^ original, 2, 0, stop) != 0
                tests["wrong parity"] += (new ^ original) & 1
                # General sections at a power of two, using Frobenius.
                for step in (2, 4, 8):
                    power = 1
                    for _ in range(step - 1):
                        power = multiply(power, v, stop)
                    noise = rng.getrandbits(stop)
                    for i in range(base % step, stop, step):
                        noise &= ~(1 << i)
                    candidate = u ^ multiply(noise, power, stop)
                    changed = multiply(candidate, v, stop) ^ original
                    assert section(changed, step, base % step, stop) == 0
                    assert section(changed, stride, base, stop) == 0
                    tests["sections"] += 1
                wrong = sum(((original >> i) & 1) << (i % stride)
                            for i in range(stop) if i % stride == base % stride)
                tests["alias losses"] += ((wrong >> (base % stride)) & 1) != (original >> base & 1)
                tests["panels"] += 1
    # A small stride can connect two different requested addresses.
    for f in (first, second):
        stride = f(1)
        assert stride > 0 and f(0) + stride == f(1)
        tests["nondiagonal"] += 1
    assert all(tests.values())
    print("projection", dict(tests))


def normalize(steps, lengths):
    shift = 0
    for p, size in zip(steps, lengths, strict=True):
        if p < 0:
            shift += -p if size is None else p * (size - 1)
    return shift, [abs(p) for p in steps]


def direct_coefficients(steps, lengths, stop):
    values = bytearray(stop)
    values[0] = 1
    for p, length in zip(steps, lengths, strict=True):
        if length is None:
            for i in range(p, stop):
                values[i] ^= values[i - p]
        else:
            result = bytearray(stop)
            for i, flag in enumerate(values):
                if flag:
                    for j in range(i, min(i + p * length, stop), p):
                        result[j] ^= 1
            values = result
    return values


def reduced_period(steps, lengths, odd):
    if not steps:
        return 1, 1, [0, 1]
    level = max(map(order, steps)) + (len(steps) - 1).bit_length()
    period = odd << level
    numerator = (1 << period) ^ 1
    endpoints = [0]
    for p, length in zip(steps, lengths, strict=True):
        numerator = divide_binomial(numerator, p)
        if length is not None:
            endpoints += [i + length * p for i in endpoints]
    assert numerator.bit_length() <= period
    return period, numerator, endpoints


def periodic_checks():
    rng = Random(2271)
    tests = Counter()
    for i in range(180):
        odd = rng.choice((1, 3, 5, 15))
        h = rng.randrange(1, 5)
        n = 1 << rng.randrange(2, 6)
        f = rng.choice((first, second))
        d = i % 5
        choices = [v for v in range(1, odd + 1, 2) if odd % v == 0]
        raw = [rng.choice((-1, 1)) * rng.choice(choices) * (1 << rng.randrange(7))
               for _ in range(d)]
        if d >= 2 and i % 4 == 0:
            raw[1] = raw[0]
        lengths = [rng.choice((None, 2, 3, 5)) for _ in raw]
        shift, steps = normalize(raw, lengths)
        period, numerator, endpoints = reduced_period(steps, lengths, odd)
        stop = min(10000, 3 * period + 99)
        direct = direct_coefficients(steps, lengths, stop)
        for y, bit in enumerate(direct):
            expected = sum(numerator >> ((y - b) % period) & 1
                           for b in endpoints if y >= b) % 2
            assert expected == bit
            tests["quotients"] += 1
            if y + period < stop and bit != direct[y + period]:
                tests["missed endpoints"] += 1
        least = min(map(order, steps), default=0)
        greatest = max(map(order, steps), default=0)
        level = greatest + (max(1, d) - 1).bit_length()
        window = max(0, level - h)
        delta = 1 << window
        offset = rng.randrange(-100, 60) - shift
        coords = [f(t) for t in range(-n // 2, n // 2)]
        for phi in (lambda a: a, lambda a: 5 * a + 3,
                    lambda a: a + 2 * a * a, lambda a: -a):
            def value(a):
                return offset + (odd << h) * phi(a)

            def read(a):
                total = 0
                for y, b in product(coords, endpoints):
                    diff = value(a) - y - b
                    if diff >= 0:
                        total ^= numerator >> (diff % period) & 1
                return total

            crossings = 0
            values = [read(a) for a in range(32 + delta)]
            for a in range(32):
                lo, hi = sorted((value(a), value(a + delta)))
                assert (hi - lo) % period == 0
                changed = values[a] != values[a + delta]
                relevant = sum(lo < y + b <= hi and (lo - y - b) % (1 << least) == 0
                               for y, b in product(coords, endpoints))
                assert not changed or relevant
                crossings += relevant
                tests["changes"] += changed
                tests["transitions"] += 1
            per_endpoint = max(1, n >> min(h, least)) * (delta >> max(0, least - h))
            assert crossings <= len(endpoints) * per_endpoint
            tests["strict sparsity"] += per_endpoint < n * delta
    assert all(tests.values())
    print("periods", dict(tests))


def grid_checks():
    rng = Random(2272)
    tests = Counter()
    for r, q in product((2, 3, 4), (2, 3, 4)):
        points = list(product(range(q), repeat=r))
        design = []
        for x in points:
            row = 0
            for i in range(r):
                address = sum(v * q**j for j, v in enumerate(x[:i] + x[i + 1:]))
                row ^= 1 << (i * q**(r - 1) + address)
            design.append(row)
        dimension = len(points) - (q - 1)**r
        assert rank(design) == dimension
        boundary = [i for i, x in enumerate(points) if 0 in x]
        assert len(boundary) == rank([design[i] for i in boundary]) == dimension
        tests["grid ranks"] += 1
        for _ in range(12):
            # Random linear image of functions each omitting an axis.
            strings = [rng.getrandbits(20) for _ in range(r * q**(r - 1))]
            words = []
            for row in design:
                mask = row
                word = 0
                while mask:
                    bit = order(mask)
                    mask ^= 1 << bit
                    word ^= strings[bit]
                words.append(word)
            leading = [order(w) for w in words if w]
            assert len(set(leading)) <= rank(words) <= dimension
            # A random subset of successful vertices, including duplicates.
            labels = [rng.getrandbits(20) for _ in points]
            correct = [order(w) for w, y in zip(words, labels, strict=True)
                       if w and y >> order(w) & 1]
            repeated = sum(comb(c, 2) for c in Counter(correct).values())
            assert len(correct) <= dimension + repeated
            tests["repeated"] += repeated
            # Sparse images create large sets of blank vertices.
            short = [z & 3 for z in words]
            empty = [v for v, z in zip(design, short, strict=True) if not z]
            assert len(points) * rank(empty) >= len(empty) * dimension
            distinct = {order(z) for z in short if z}
            assert len(distinct) + rank(empty) <= dimension
            tests["blank sets"] += bool(empty)
            if q == 2:
                total = 0
                for w in words:
                    total ^= w
                assert total == 0
            tests["images"] += 1
        # Arbitrarily changing the scan order per vertex invalidates this bound.
        constant = (1 << len(points)) - 1
        proposals = {i for i in range(len(points)) if constant >> i & 1}
        assert len(proposals) > dimension
        tests["adaptive order"] += 1
    print("grids", dict(tests))


def piecewise_check():
    tests = Counter()
    for bits in (6, 7, 8):
        size = 1 << bits
        for flip in (1, 3, 8, 12):
            values = [a ^ flip for a in range(size)]
            for i in range(1, size):
                assert order(values[i] - values[i - 1]) == 0
            for step in (1, 2, 4, 8):
                for t in range(0, size, 5):
                    for residue in range(step):
                        # XOR changes only a low block, so each block of the
                        # next power of two maps to itself, preserving congruences.
                        block = 1 << flip.bit_length()
                        observed = 0
                        for i in range(residue, size - step, step):
                            assert order(values[i + step] - values[i]) == order(step)
                            if (values[i] < t) != (values[i + step] < t):
                                observed += 1
                        assert observed <= 2 * block
                        tests["thresholds"] += 1
                        tests["nonmonotone"] += observed > 1
    assert tests["nonmonotone"]
    print("pieces", dict(tests))


def mixed_grid_check():
    """Compare the empty-gap support cover to actual folded convolutions."""
    rng = Random(2274)
    tests = Counter()
    for d in range(1, 6):
        for _ in range(32):
            odd = rng.choice([3, 5, 15])
            h = rng.randint(1, 3)
            scale = odd << h
            cuts = list(range(1, d + 2))
            e = (d - 1).bit_length()
            b = 1 << (d + e + 2)
            modulus = scale * b
            steps = [rng.choice([v for v in range(1, odd + 1, 2) if odd % v == 0])
                     << rng.randrange(h + d + 3) for _ in range(d)]
            if _ < 4:
                steps = [1 << (h + j) for j in range(d)]
            lengths = [rng.choice((2, 3, 4, 7)) for p in steps]
            start = rng.randrange(modulus)
            series = {start}
            for p, size in zip(steps, lengths, strict=True):
                updated = set()
                for y in series:
                    for i in range(size):
                        updated.symmetric_difference_update([(y + i * p) % modulus])
                series = updated
            shifts = [scale << (s + e) for s in cuts[:-1]]
            direct = series
            for shift in shifts:
                direct = direct ^ {(y + shift) % modulus for y in direct}
            projected = {y // scale for y in direct if y % scale == 0}
            table = {y // scale for y in series if y % scale == 0}
            for shift in shifts:
                table = table ^ {(y + shift // scale) % b for y in table}
            assert table == projected
            tests["projected"] += 1
            tests["nonempty"] += bool(table)
            if min(map(order, steps)) >= h + cuts[0]:
                assert len({z % 2 for z in table}) <= 1
                tests["all high"] += 1
                continue
            j = next(i for i in range(d) if all(
                not h + cuts[i] <= order(p) < h + cuts[i + 1] for p in steps))
            numerator = (1 << shifts[j]) ^ 1
            offsets = {start}
            high = []
            for p, length in zip(steps, lengths, strict=True):
                if order(p) < h + cuts[j]:
                    numerator = divide_binomial(numerator, p)
                    offsets |= {(a + length * p) % modulus for a in offsets}
                else:
                    high.append(p)
            for i, shift in enumerate(shifts):
                if i != j:
                    offsets |= {(a + shift) % modulus for a in offsets}
            if j == d - 1:
                assert not high
                tests["last"] += 1
            if high:
                tests["mixed"] += 1
            period = (1 << (h + cuts[j + 1])) if high else modulus
            for z in table:
                assert any(((z * scale - a) % period) < numerator.bit_length()
                           for a in offsets)
            tests["interval hits"] += len(table)
    # Without first emptiness, an earlier unspent high step can generate
    # several translates. Dropping all of them misses the second one.
    original = (1 << 100) - 1
    original ^= original << 32
    for shift in (4, 16):
        original ^= original << shift
    wrong = divide_binomial((1 << 16) | 1, 1)
    wrong ^= wrong << 4
    wrong ^= wrong << 100
    assert original >> 32 & 1 and not (wrong >> 32 & 1)
    assert original == wrong ^ (wrong << 32)
    assert tests["last"] and tests["interval hits"] and tests["mixed"]
    print("empty gap", dict(tests))


def trie_checks():
    rng = Random(2722)
    tests = Counter()
    for h in (2, 4, 8, 16, 32):
        for trial in range(18):
            strings = [rng.getrandbits(10) for _ in range(2 * h)]
            if not trial:
                strings = [0] * h + [(1 << (i % 10)) for i in range(h)]
            lists = [set() for _ in strings]
            nodes = [list(range(len(strings)))]
            for j in range(10):
                next_nodes = []
                for node in nodes:
                    left = [i for i in node if not (strings[i] >> j & 1)]
                    right = [i for i in node if strings[i] >> j & 1]
                    if left and right:
                        for i in min((left, right), key=len):
                            lists[i].add(j)
                    next_nodes += [part for part in (left, right) if part]
                nodes = next_nodes
            assert max(map(len, lists)) <= h.bit_length()
            for a, b in product(range(h), range(h, 2 * h)):
                if strings[a] != strings[b]:
                    assert order(strings[a] ^ strings[b]) in lists[a] | lists[b]
                    tests["covered"] += 1
                else:
                    tests["equal"] += 1
    print("tries", dict(tests))


def mixed_controls():
    tests = Counter()
    # The wide product 1/((1+X)(1+X^D)) has a genuine mixed difference.
    for f in (first, second):
        for m in range(3, 8):
            n = 1 << m
            values = [f(t) for t in range(-n // 2, n // 2)]
            for s in range(1, m + 3):
                period = 1 << s
                for target in range(1, 6 * n * n, max(1, n * n // 8)):
                    selected = [y for y in values if y <= target]
                    direct = sum(1 + (target - y) // period for y in selected)
                    full = len(selected) // period * period
                    # Increasing t selected by the convex clip is consecutive.
                    assert sorted(y % period for y in selected[:full]) == [
                        i for i in range(period) for _ in range(full // period)]
                    summed = full * target - sum(selected[:full]) - full * (period - 1) // 2
                    assert summed % period == 0
                    total = full + summed // period
                    total += sum(1 + (target - y) // period for y in selected[full:])
                    assert total == direct
                    tests["full blocks"] += bool(full)
                    tests["partial"] += len(selected) > full
                    if s >= 3:
                        def entry(z):
                            return sum(1 + (z - y) // period for y in values if y <= z) % 2

                        a = 2
                        b = 2 * period
                        tests["wide mixed"] += sum(entry(target + shift)
                                                   for shift in (0, a, b, a + b)) % 2
    assert all(tests.values())
    print("wide", dict(tests))


def prime_divisors(x):
    if x < 0:
        x = -x
    p = 2
    while p * p <= x:
        if x % p == 0:
            yield p
            while x % p == 0:
                x //= p
        p += 1
    if x > 1:
        yield x


def singular_checks():
    tests = Counter()
    for threshold, width, gap in product((7, 11, 13), (1, 2, 4), (7, 10, 12)):
        for a, b in product(range(1, 4), repeat=2):
            values = [a * j + b * (1 << gap) for j in range(1, width + 1)]
            assert len(set(values)) == width
            primes = {p for z in values for p in prime_divisors(z) if p > threshold}
            for p in primes:
                assert gcd(a, p) == 1
                assert sum(z % p == 0 for z in values) <= (width - 1) // p + 1
            tests["nonunit singular"] += sum(any(z % p == 0 for p in primes) for z in values)
            tests["gaps"] += len(values)
    print("singular", dict(tests))


def companion_checks():
    rng = Random(374)
    tests = Counter()
    for size in (32, 64, 128):
        for r in (2, 3, 4):
            # A sum of periodic bits missing a shift direction at each term.
            steps = [1 << j for j in range(r)]
            bits = [rng.getrandbits(6) for _ in range(1 << (r - 1))]
            marks = [bits[x % len(bits)] for x in range(size)]
            truth = [rng.getrandbits(6) for _ in range(size)]
            for mask in range(1, 1 << r):
                chosen = order(mask)
                base = sum(step for i, step in enumerate(steps) if mask >> i & 1) - steps[chosen]
                for width in (2, 5):
                    lhs = rhs = 0
                    for x in range(size):
                        for b in range(1, width + 1):
                            shift = base + steps[chosen] * b
                            lhs += (truth[x] & marks[(x + shift) % size]).bit_count()
                            rhs += (marks[x] & truth[(x - shift) % size]).bit_count()
                            tests["wraps"] += x + shift >= size
                    assert lhs == rhs
                    tests["reverse"] += 1
            for x in range(size):
                total = 0
                for mask in range(1 << r):
                    offset = sum(step for i, step in enumerate(steps) if mask >> i & 1)
                    total ^= marks[(x + offset) % size]
                assert total == 0
                tests["cubes"] += 1
    for s in (2, 3, 5):
        for pivot in range(s - 1, 15):
            ys = [rng.randrange(20) for _ in range(24)]
            # Unequal sizes of the selected set on equally weighted trials.
            sizes = [0, 1, 2, 9]
            exact = sum(sum(sorted(ys, reverse=True)[:g]) for g in sizes)
            slope = comb(pivot, s - 1)
            upper = sum(sizes) * (pivot * slope - comb(pivot, s))
            upper += len(sizes) * sum(comb(y, s) for y in ys)
            assert exact * slope <= upper
            tests["menu tangents"] += 1
    # A lone odd part can still require the wheel factor in a gap.
    changes = sum(((5 * a >> 4) ^ (5 * (a + 2) >> 4)) & 1 for a in range(16))
    assert changes == 10
    print("companions", dict(tests), "single odd part flips", changes)


def sparse_caps(rate, positions):
    copies = 1 << 25
    caps = {s: positions * comb(copies, s) * factorial(s) * rate**s * (1 + F(1, 2**700))
            for s in range(2, 33)}
    for g in (1, 10, 16, 64):
        cost, s, pivot = menu_bound(caps, g, copies)
        limit = max(r for r in range(1, 20) if ((1 << r) - 1) * cost + F(1, 2**50) < F(1, 2))
        print("expected marks", g, "per mask", float(cost), s, pivot,
              "max directions", limit, "ceiling", float(((1 << limit) - 1) * cost))
        if g == 10:
            assert limit >= 12
            print("10-mark d4, d5, d12", *(float(((1 << r) - 1) * cost) for r in (4, 5, 12)))
    for r in range(4, 17):
        m, h = 166096402, 110944625
        delta = (m + r - 1) // r
        spread = h - delta - 700
        assert 128 + (r - 1) * delta >= m + 192 + spread + 5 - h
        assert h - 4 - spread - delta >= 600
        assert 128 + (r - 1) * delta + 26 < m
        assert 65 + 128 + 25 - 396 + 67 + 26 + r < -60
        if r in (4, 5, 12, 16):
            print("spread", r, spread)


def proposal_bound(bits, choices, hidden=25):
    # Sum over gap lists as in the hidden-window sieve.
    copies = 1 << hidden
    caps = {}
    for s in range(2, 33):
        unit = F("30.865") / (83048000 * F(".69314718"))
        caps[s] = (1 + F(1, 2**700)) * (1 << bits) * comb(copies, s) * s * factorial(s) * unit**s
    return menu_bound(caps, choices, copies)


def physical():
    k = 166096420
    m, b, h = k - 18, k + 378, 110944625
    positions = 15 * 2**22
    assert b - m == 396 and 2 * 83048000 <= b - 700
    two = [128, 83042000]
    four = [128 + i * ((m + 3) // 4) for i in range(4)]
    group = proposal_bound(22, 26)
    print("trie single-side", float(group[0]), group[1:], "all", float(30 * group[0]))
    assert 30 * group[0] < F(".02")
    for axes, spread, shift_bits in [(two, 27890000, 25), (four, 69420000, 68)]:
        levels = [0] + [h + s + 1 - 5 - spread for s in axes[:-1]]
        assert axes[-1] >= m + 192 + spread + 5 - h
        costs = []
        for axis, depth in zip(axes, levels, strict=True):
            # A branch, an endpoint, a debit for crossing the branch boundary.
            worst = max(axis + shift_bits - b,
                        axis + shift_bits - 396 - depth)
            costs.append(32 + 32 + 1 + worst)
        assert max(costs) <= -131
        print("axes", axes, "minimum depths", levels, "exception exponents", costs)
    rates = F("30.865") / (83048000 * F(".69314718"))
    sparse_caps(rates, positions)
    # Uniformly random positive multipliers through 2^64. All gaps are <2^125000000.
    limit = 125000000
    worst = F(limit, 25 * (2**25 - 2))
    assert worst < F(".15")
    mean = 2 * (F(1, 2**25) + F(1 + limit, 2**64))
    assert 1 + mean / (1 - worst) < F("1.000001")
    pair = (1 + F(1, 2**700)) * 2 * rates**2 * F("1.000001")
    print("log inflation", float(mean), "per pair", float(pair), "position union", float(positions * pair))
    overhead = F(1, 2**24)
    assert 32 + 32 + 1 + 128 + 68 - 396 + 67 + 26 + 12 <= -30
    assert 32 + 32 + 1 + 128 + 68 - 396 + 67 + 4 <= -64
    for r in range(2, 6):
        values = []
        for size in range(2, 16):
            n = size**r
            bound = 1 - F((size - 1)**r, n) + F(n - 1, 2) * positions * pair + overhead
            values.append((bound, size))
        bound, size = min(values)
        print("rank ceiling", r, size, float(bound))
        if r == 4:
            assert size == 8 and bound < F(".49")
            plain = 1 - F(7**4, 8**4) + F(8**4 - 1, 2) * positions * pair / (1 - worst)
            print("coarse fixed", float(plain))
    single = F(".2811038975") / 2**21
    false = F("8.4e-9") / 2**21
    errors = positions * (single - 15 * pair - false - F(1, 2**60))
    print("cube expected Hamming lower", float(errors))
    assert errors > F("8.4324")
    q = 7
    rho = 1 - F((q - 1)**4, q**4)
    exact = rho + (1 - rho) * F(".495473") + F(q**4 - 1, 2) * positions * pair + overhead + positions * false
    assert exact < F(".772")
    print("complete bitmap upper", float(exact))
    for d, wheel_cost in [(4, 55151334), (5, 41523000)]:
        e = (d - 1).bit_length()
        cuts = [256]
        for i in range(d):
            cuts.append(cuts[-1] + 256 + e + 67 + (wheel_cost if i + 1 < d else 0))
        assert cuts[-1] <= b and cuts[-2] + e + 70 < b - 200
        assert 2 * d - 1 - 256 + 3 * d + 26 + 134 < -70
        assert max(cuts[:-1]) + e + 70 < 166096798
        print("without theta", d, cuts)
    # For this wider grid use the full exponent in the singular-factor bound.
    worst = F(b, 25 * (2**25 - 2))
    assert 1 + 2 * (F(1, 2**25) + F(1 + b, 2**64)) / (1 - worst) < F("1.000001")


if __name__ == "__main__":
    projection_checks()
    periodic_checks()
    grid_checks()
    piecewise_check()
    mixed_grid_check()
    trie_checks()
    mixed_controls()
    singular_checks()
    companion_checks()
    physical()
