"""Full wheel lifts on complete and partial blocks, with two guard bands."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
from math import gcd, isqrt, prod

from flint import fmpz

from prime_cache_edges import actual_points
from prime_norm_tree import moments
from prime_row_origin import crt


def designs():
    for guards, base in (((5,), ()), ((11,), ()), ((5,), (7,)), ((5, 11), ()),
                         ((5, 11), (7,)), ((5, 11, 17), ())):
        length = len(guards)
        for dyadic in (2, 4, 8):
            wheel = dyadic * prod(base + guards)
            if wheel > 2000:
                continue
            low = {dyadic: (dyadic // 2 - 1) * pow(3, -1, dyadic)}
            slope = {dyadic: 0}
            for p in base:
                low[p] = -30 * pow(96, -1, p)
                slope[p] = 0
            for i, p in enumerate(guards):
                low[p] = (-(length + i) * (2 * i + 1) - 31) * pow(96, -1, p)
                slope[p] = (2 * i + 1) * pow(96, -1, p)
            anchor = 31 + 96 * (wheel**2 + crt(low))
            assert (anchor + 1) % (32 * dyadic) == 16 * dyadic
            for index in range(2):
                step = 96 * (5 * wheel**2 + crt(slope) + index * wheel)
                assert all(gcd(anchor + i * step, 96 * wheel) == 1 for i in range(length))
                yield wheel, anchor, step, guards, base


def forbidden(anchor, step, wheel, guards):
    length = len(guards)
    for i, p in enumerate(guards):
        first = anchor + (length + i) * step
        second = anchor + (step + length - 1 - i) * step
        inverse = pow(96 * wheel // p, -1, p)
        assert first % p == second % p == 0
        yield p, (-(first // p) * inverse) % p, (-(second // p) * inverse) % p


def permitted(anchor, step, wheel, guards, size, stats):
    exclusions = list(forbidden(anchor, step, wheel, guards))
    allowed = []
    for a in range(size):
        first = all(a % p != u for p, u, _ in exclusions)
        passed = first and all(a % p != v for p, _, v in exclusions)
        label = anchor + 96 * wheel * a
        for i, p in enumerate(guards):
            g = len(guards) + i
            h = step + len(guards) - 1 - i
            if (label + g * step) % p**2 == 0 or (label + h * step) % p**2 == 0:
                assert not passed
                break
        else:
            assert passed
        allowed.append(passed)
        stats["first guard alone wrong"] += first != passed
    return allowed


def progression(first, gap, size):
    """Independent signed divisor count on every label, including moving square cut."""
    last = first + (size - 1) * gap
    out = [0] * size
    for u in range(1, isqrt(last) + 1):
        if gcd(u, gap) > 1:
            continue
        start = max(0, (u * u - first) // gap + 1)
        start += (-first * pow(gap, -1, u) - start) % u
        sign = 1 if u % 3 == 1 else -1
        for j in range(start, size, u):
            out[j] += sign
    assert min(out) >= 0
    return out


def bases(wheel, first):
    ys = defaultdict(list)
    for y in range(3, 16 * wheel, 16):
        ys[(y * y - 9) // 32 % wheel].append(y)
    address = (first - 31) // 96
    for x in range(1, 12 * wheel, 4):
        if x % 3:
            target = (address - (x * x - 1) // 24) % wheel
            for y in ys[target]:
                yield x, y


def projected(first, wheel, size, expected_classes, stats):
    gap = 96 * wheel
    upper = first + gap * size
    limit_x, limit_y = isqrt((upper - 1) // 4), isqrt((upper - 1) // 3)
    groups = {}
    counts, dropped, uncut = [0] * size, [0] * size, [0] * size
    for x, y in bases(wheel, first):
        carry, rem = divmod(4 * x * x + 3 * y * y - first, gap)
        assert rem == 0
        hits = []
        groups[x, y] = hits
        dx, dy = 12 * wheel, 16 * wheel
        for u in range(-((limit_x + x) // dx), (limit_x - x) // dx + 1):
            for v in range(-((limit_y + y) // dy), (limit_y - y) // dy + 1):
                linear = x * u + y * v
                a = (carry + linear) % wheel
                if a < size:
                    uncut[a] += 1
                norm = 4 * (x + dx * u)**2 + 3 * (y + dy * v)**2
                if not first <= norm < upper:
                    continue
                assert norm == first + gap * a and a < size
                assert a == carry + linear + wheel * (6 * u**2 + 8 * v**2)
                hits.append((a, u, v))
                counts[a] += 1
                if linear % wheel < size:
                    dropped[linear % wheel] += 1
                stats["nonunit x"] += gcd(x, wheel) != 1
                stats["nonunit y"] += gcd(y, wheel) != 1
                stats["both nonunit"] += gcd(x, wheel) != 1 and gcd(y, wheel) != 1
    assert len(groups) == expected_classes
    stats["base classes"] += len(groups)
    stats["omitted carry errors"] += sum(a != b for a, b in zip(counts, dropped))
    stats["no real cut errors"] += sum(a != b for a, b in zip(counts, uncut))
    return counts, groups


def check_groups(first, wheel, counts, groups, allowed, stats, sample):
    prime = [bool(fmpz(first + 96 * wheel * a).is_prime()) for a in range(len(counts))]
    assert all(n == 1 for n, yes in zip(counts, prime) if yes)
    stats["raw labels"] += len(counts)
    stats["representations"] += sum(counts)
    sample["uniform total"] += sum(allowed)
    sample["uniform prime"] += sum(ok and yes for ok, yes in zip(allowed, prime))
    pairs = Counter()
    for (x, y), hits in groups.items():
        cut = [(a, u, v) for a, u, v in hits if allowed[a]]
        if not cut:
            continue
        num = len(cut)
        primes = sum(prime[a] for a, _, _ in cut)
        sample["point total"] += num
        sample["point prime"] += primes
        sample["class total"] += 1
        sample["class prime"] += Fraction(primes, num)
        sample["singleton total"] += num == 1
        sample["singleton prime"] += primes if num == 1 else 0
        for (a, u, v), (b, j, t) in permutations(cut, 2):
            d, e = j - u, t - v
            assert (b - a - d * x - e * y) % wheel == 0
            pairs[d, e] += 1
        stats["factorial moment"] += num * (num - 1)
    assert all(pairs[-d, -e] == count for (d, e), count in pairs.items())
    stats["pair histogram"] += pairs.total()


def prefix(values):
    result = [(0, 0, 0)]
    for triple in values:
        result.append(tuple(x + y for x, y in zip(result[-1], triple)))
    return result


def trees(rows, reference, mask, context, global_seen, stats):
    table = prefix(moments([i for i, count in enumerate(row) for _ in range(count)] if ok else [])
                   for row, ok in zip(zip(*rows), mask))
    independent = prefix(tuple(sum(i**j * count for i, count in enumerate(row)) for j in range(3))
                         if ok else (0, 0, 0) for row, ok in zip(zip(*reference), mask))
    assert table == independent
    stats["prefix triples"] += len(table) - 1
    local = {}
    pending = [(0, len(mask))]
    while pending:
        lo, hi = pending.pop()
        if hi - lo <= 1:
            continue
        mid = (lo + hi) // 2
        parent = tuple(v - u for u, v in zip(table[lo], table[hi]))
        child = tuple(v - u for u, v in zip(table[lo], table[mid]))
        stats["equal parent different children"] += global_seen.setdefault(
            (context, lo, hi, parent), child) != child
        stats["within row different locations"] += local.setdefault((hi - lo, parent), child) != child
        pending.extend(((lo, mid), (mid, hi)))


def panel():
    stats, sample, history = Counter(), Counter(), {}
    for wheel, anchor, step, guards, base in designs():
        length = len(guards)
        dyadic = wheel // prod(guards + base)
        expected = 2 * dyadic * prod(p + (1 if p % 3 == 2 else -1) for p in guards + base)
        for block, size in enumerate((wheel, wheel, wheel // 3)):
            first = anchor + 96 * wheel**2 * block
            mask = permitted(first, step, wheel, guards, size, stats)
            rows, independent = [], []
            for i in range(length):
                lower = first + i * step
                counts, groups = projected(lower, wheel, size, expected, stats)
                reference = progression(lower, 96 * wheel, size)
                assert counts == reference
                if wheel <= 110:
                    labels = [lower + 96 * wheel * a for a in range(size)]
                    seen = Counter(a for a, _, _ in actual_points(labels))
                    assert counts == [seen[a] for a in range(size)]
                    stats["direct norm labels"] += size
                check_groups(lower, wheel, counts, groups, mask, stats, sample)
                rows.append(counts)
                independent.append(reference)
            for guarded in (False, True):
                context = wheel, block, guarded
                trees(rows, independent, mask if guarded else [True] * size, context, history, stats)
            stats["blocks"] += 1
    assert stats["factorial moment"] == stats["pair histogram"] > 0
    assert sample["point prime"] == sample["uniform prime"]
    assert all(stats[key] for key in ("both nonunit", "equal parent different children",
                                     "omitted carry errors", "no real cut errors",
                                     "first guard alone wrong"))
    print("full and partial wheel blocks", dict(stats))
    for mode in ("uniform", "point", "class", "singleton"):
        total = sample[mode + " total"]
        prime_mass = sample[mode + " prime"]
        print(mode, total, float(prime_mass), float(prime_mass / total))


if __name__ == "__main__":
    panel()
