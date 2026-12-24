"""Test the cube-specific orientation recurrence and partial input scaling."""

from collections import Counter
from functools import cache
from itertools import product
from random import Random

from gfn_aligned_carry import paired
from gfn_discovery_trit_coset import EXTRA, FIXED, N, PARTS, R, RIGHT, T
from gfn_discovery_trit_narrow_price import fold, schedule, weighted
from gfn_discovery_trits import first, second
from gfn_discovery_trits_price import ordered_cube, root_of_order
from gfn_dither import center


def choice(remainder, left, group, natural, alternate):
    # The last two S bits encode -4r mod 3. For r=0 both 00 and 11 work.
    if left == 1:
        flag = -2 * remainder % 3
        assert flag <= 1
    elif left == 2:
        flag = (alternate, 1, 0)[remainder]
    else:
        flag = 0 if natural > 0 else group & 1
    reverse, child = divmod(2 * remainder + flag, 3)
    return flag, reverse, child


@cache
def seeds(height, h, natural, remainder=0, alternate=0):
    """Indices of the intervals reached by following the plain input arms."""
    nodes = [(0, remainder)]
    for depth in range(h):
        following = []
        for group, (path, r) in enumerate(nodes):
            _, reverse, child = choice(r, height - depth, group, natural - depth, alternate)
            following.extend([(2 * path + reverse, child)] * 2)
        nodes = following
    return frozenset(path for path, _ in nodes)


def transform(data, q, base, height, root, unity, h, natural, remainder=0,
              alternate=0, fault=None):
    size = len(data) >> height
    powers = [pow(base, i, q) for i in range(size)]
    selected = seeds(height, h, natural, remainder, alternate)
    width = len(data) >> h
    marks = [i // width in selected for i in range(len(data))]
    values = [v * powers[i % size] % q if mark and fault != "seed" else v
              for i, (v, mark) in enumerate(zip(data, marks, strict=True))]
    half = (q + 1) // 2

    def visit(row, flags, z, omega, left, group, r, parent):
        if left == 0:
            assert r == 0 and (all(flags) or fault == "reverse")
            # The cyclic size-one control tests the pure cube without division.
            if size == 1:
                return [pow(row[0], 3, q)]
            twist = z * pow(base, -size, q) % q
            raw = ordered_cube(row, twist, q)
            total = sum(raw)
            # Forward prefix, independent of the signed reverse implementation.
            correction = z * total * pow(pow(base, size, q) - z, -1, q) % q
            out = []
            for i, v in enumerate(raw):
                correction = (correction + v) % q
                out.append(correction * pow(base, -1 - i, q) % q)
            return out

        flag, reverse, child = choice(r, left, group, natural - (height - left), alternate)
        if fault == "square":
            reverse = parent
        if fault == "reverse" and left == height:
            reverse ^= 1
        w = pow(z, 1 << (left - 1), q)
        factor = pow(w, -1, q) if reverse else w
        m = len(row) // 2
        low, high, inherited = [], [], []
        for i in range(m):
            a, b = (i + m, i) if reverse else (i, i + m)
            ratio = flags[a] - flags[b]
            twiddle = factor
            if ratio and fault != "root":
                twiddle = factor * pow(powers[i % size], ratio, q) % q
            low.append((row[a] + twiddle * row[b]) % q)
            high.append((row[a] - twiddle * row[b]) % q)
            inherited.append(flags[a])
        next_omega = omega**2 % q
        a = visit(low, inherited, z, next_omega, left - 1, 2 * group, child, flag)
        b = visit(high, inherited, z * omega % q, next_omega, left - 1, 2 * group + 1, child, flag)
        sums = [(u + v) * half % q for u, v in zip(a, b, strict=True)]
        diff = [(u - v) * half % q for u, v in zip(a, b, strict=True)]
        if flag:
            return [v * w % q for v in diff] + sums
        return sums + [v * pow(w, -1, q) % q for v in diff]

    return visit(values, marks, root, unity, height, 0, remainder, 0)


def reference(data, beta, q):
    """Literal ordered triples, skipping only coefficients equal to zero."""
    n = len(data)
    out = [0] * n
    entries = [(i, x) for i, x in enumerate(data) if x]
    for (i, x), (j, y), (k, z) in product(entries, repeat=3):
        wraps, position = divmod(i + j + k, n)
        out[position] += x * y * z * beta**wraps
    return [v % q for v in out]


def check(data, expected, q, base, height, root, unity, h, natural, r, alternate, counts,
          controls=False):
    beta = pow(root, 1 << height, q)
    scale = pow(beta, r, q)

    def matches(fault):
        result = transform(data, q, base, height, root, unity, h, natural, r, alternate, fault)
        if len(data) > 1 << height:
            result = [base * x - (result[i - 1] if i else beta * result[-1])
                      for i, x in enumerate(result)]
        return [x * scale % q for x in result] == expected

    assert matches(None)
    counts["transforms"] += 1
    counts["coefficients"] += len(data)
    if h == 0 and natural == 1 and height == 4:
        assert not matches("square")
        counts["square"] += 1
    if controls:
        for fault in ("reverse", "root", "seed"):
            counts[fault] += not matches(fault)


def short():
    counts = Counter()
    for data in product(range(5), repeat=4):
        # X^4=1, width 1. There are four possible terminating orientation strings.
        cube = reference(data, 1, 5)
        for r, alt in ((0, 0), (0, 1), (1, 0), (2, 0)):
            check(data, cube, 5, 2, 2, 1, 2, 0, 0, r, alt, counts)
        # X^4=-1, width 2. Both terminal orientations and both seed lengths.
        cube = reference(data, -1, 5)
        for r, h in product(range(2), repeat=2):
            check(data, cube, 5, 2, 1, 2, -1, h, 0, r, 0, counts, controls=h == 1)
    # X^8=-1 over F17 with all sign corners and all terminating two-bit strings.
    for data in product((-1, 1), repeat=8):
        cube = reference(data, -1, 17)
        for r, alt in ((0, 0), (0, 1), (1, 0), (2, 0)):
            for h in range(3):
                check(data, cube, 17, 2, 2, 2, 4, h, 0, r, alt, counts)
    assert min(counts[k] for k in ("reverse", "root", "seed")) > 0
    print("Short rings", dict(counts))


def physical():
    rng = Random(20261223327)
    counts = Counter()
    for plan, q in product((first(), second()), EXTRA):
        base = plan.radix
        for size in (4, 8):
            order = 2 * N // size
            if (q - 1) % order:
                continue
            z = root_of_order(q, order)
            unity = pow(z, order // 16, q)
            data = [0] * (16 * size)
            # A mandatory nonzero seed makes removing the initial scale observable.
            data[1] = rng.randrange(1, q)
            for i in rng.sample(range(2, len(data)), 11):
                data[i] = rng.randrange(1, q)
            cube = reference(data, pow(z, 16, q), q)
            for natural, h in product((1, 2), (0, 2, 3, 4)):
                check(data, cube, q, base, 4, z, unity, h, natural, 0, 0, counts, controls=h == 4)

        # Scaling a six-term S row includes the level and changes the paired constant.
        for a, i in product((1, 3, 9), range(8)):
            c = pow(base, i, q)
            words = [rng.randrange(-t, t + 1) for t in RIGHT] + [rng.randrange(-82150, 82151)]
            row = [center(R * c * a * t, q) for t in PARTS] + [center(R * c * T, q)]
            digit = sum(a * x * t for x, t in zip(words[:-1], PARTS, strict=True)) + T * words[-1]
            assert (paired(words, row) - R * c * digit) % q == 0
            counts["carry rows"] += 1
    assert counts["square"] == 22
    assert all(counts[k] == 44 for k in ("reverse", "root", "seed"))
    print("Physical orders, short subtrees", dict(counts))


def root_changes(height, h, natural):
    selected = seeds(height, h, natural)
    nodes = [([i in selected for i in range(1 << h)], 0)]
    changes = 0
    for depth in range(h):
        following = []
        for group, (marks, r) in enumerate(nodes):
            _, reverse, child = choice(r, height - depth, group, natural - depth, 0)
            m = len(marks) // 2
            a, b = marks[:m], marks[m:]
            changes += len({x - y for x, y in zip(a, b, strict=True)} - {0})
            following.extend([(b if reverse else a, child)] * 2)
        nodes = following
    assert all(flags == [True] for flags, _ in nodes)
    return len(selected), changes


def inverse(q, levels, natural):
    """Same scalar recurrence as the narrow tariff, with like arms when S agrees."""
    unit = R // (4 if q in FIXED else 8)
    baseline = schedule(q, unit, levels, True)[0]
    states = {0: (3 * q + 1) // 2}
    for depth in range(levels - 2, 0, -1):
        same = depth == levels - 2 or depth < natural
        following = {}
        for cost, m in states.items():
            for fee, plain in ((0, m), (1, fold(q, m, unit))):
                arm = weighted(q, m)
                new = 2 * max(plain, arm) if same else plain + arm
                if new < R // 2:
                    key = cost + fee
                    following[key] = min(following.get(key, R // 2), new)
        states = following
    count = min(c + 2 for c, m in states.items() if fold(q, m, unit) <= q)
    return baseline, count


def sizes():
    for h in (2, 3, 4, 5, 6, 9):
        print("Depth, alternating and natural (seed intervals, root variants)",
              h, root_changes(18, h, 1), root_changes(18, h, h))
    for q in EXTRA:
        for size in (4, 8):
            if (q - 1) % (2 * N // size):
                continue
            levels = 21 - (size.bit_length() - 1)
            print("q, D, baseline, inverse counts at natural depths 1, 2, 5",
                  q, size, *inverse(q, levels, 1), inverse(q, levels, 2)[1], inverse(q, levels, 5)[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all checks")
    short()
    physical()
    sizes()
