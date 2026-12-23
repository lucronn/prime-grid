"""Row-side angular readouts, ordered slope pairs and direct integer controls."""

from collections import Counter, defaultdict
from math import comb, gcd, isqrt
from time import process_time

from quadratic_angular_hecke import directions
from quadratic_angular_precision import walk
from quadratic_class_product import norm_cases
from quadratic_theta_block import theta


def invariant_checks():
    checks = 0
    for h in range(2, 8):
        s = 1 << h
        half = s//2
        degree = s+half
        kernel = [0]*(degree+1)
        kernel[half] = 1
        for j in range(1, h):
            kernel[half-2**j] = 2
        assert all(kernel[degree-r] == walk(s, r) % 4 for r in range(degree+1))
        for j in range(-half, half+1):
            actual = sum(k*comb(r, (r+j)//2) for r, k in enumerate(kernel)
                         if k and abs(j) <= r and (r+j) % 2 == 0)
            expected = 1 if abs(j) == half else 2*int(j != 0 and j % 2 == 0)
            assert actual % 4 == expected
        # Dickson recurrence, retaining each coefficient modulo four.
        previous = [2]+[0]*degree
        current = [0, 1]+[0]*(degree-1)
        support = [(degree-j, k) for j, k in enumerate(kernel) if k]
        for j in range(8*s):
            result = sum(previous[i]*k for i, k in support) % 4
            assert result == int(j % (2*s) == s)
            previous, current = current, [(-previous[0]) % 4]+[
                (x-y) % 4 for x, y in zip(current, previous[1:])]
            checks += 1
    print("Invariant kernel checks", checks)


def dual_weights(n, length, modulus):
    # Reciprocal of (1+z)^n-z^n through the requested offset.
    denominator = [comb(n, k) % modulus for k in range(n)]
    weights = [1]
    for i in range(1, length):
        value = sum(denominator[k]*weights[i-k] for k in range(1, min(i+1, n)))
        weights.append(-value % modulus)
    return weights


def binomial_rows(n):
    """First row includes the dual shift. Second is reversed for the dot product."""
    first = []
    second = []
    for t in range(n):
        j = (t+n//2-1) % n
        first.append(tuple((-1)**(j-i)*comb(n-i-1, j-i) if i <= j else 0 for i in range(n)))
        second.append(tuple(comb(-t % n, n-1-i) for i in range(n)))
    return first, second


def pair_checks():
    checked = 0
    for h in range(2, 8):
        s = 1 << h
        n = s//2
        slopes = {}
        slope = 0
        for j in range(2*s):
            if j % 4 == 1:
                assert slope % 8 == 2
                slopes[(j-1)//4] = (slope-2)//8
            slope = (slope+2)*pow(1-2*slope, -1, 4*s) % (4*s)
        assert sorted(slopes.values()) == list(range(n))
        first, second = binomial_rows(n)
        for bits in range(1, 5):
            modulus = 1 << bits
            weights = dual_weights(n, 3*n, modulus)
            assert max(i for i, w in enumerate(weights) if w) == (bits-1)*n//2
            size = min(n, 1 << (bits-1))
            assert sum(bool(w) for w in weights[:n]) == size
            if n >= 8:
                unit = n//(1 << (bits-1))
                small = dual_weights(1 << (bits-1), 3*(1 << (bits-1)), modulus)
                assert all(w == (small[k//unit] if k % unit == 0 else 0)
                           for k, w in enumerate(weights))
            for t in range(n):
                j = (t+n//2-1) % n
                for i, actual in enumerate(first[t]):
                    shifted = sum(weights[k]*comb(j, i+k) for k in range(n-i))
                    assert (actual-shifted) % modulus == 0
        for p in range(n):
            for q in range(n):
                expected = int((p-q) % n == n//2)
                assert expected == int((slopes[p]-slopes[q]) % n == n//2)
                assert sum(x*y for x, y in zip(first[p], second[q])) == expected
                checked += 1
    print("Pair checks", checked)


def oriented(limit, n):
    """Unsigned horizontal Gaussian rows of slope two modulo eight."""
    for x in range(1, isqrt(limit)+1, 2):
        bound = isqrt(limit-x*x)
        first = -bound+(2*x+bound) % 8
        inverse = pow(x, -1, 8*n)
        for y in range(first, bound+1, 8):
            yield x, y, x*x+y*y, (y*inverse % (8*n)-2)//8


def build_groups(queries, counts):
    limits = Counter()
    for level, targets in queries.items():
        n = (level & -level)//4
        limits[n] = max(limits[n], max(targets))
    rows = {n: list(oriented(limit, n)) for n, limit in limits.items()}
    counts["row scans"] = sum(map(len, rows.values()))
    groups = []
    for level, targets in queries.items():
        n = (level & -level)//4
        odd = level//(4*n)
        top = max(targets)
        for a, b in directions(odd):
            tags = defaultdict(Counter)
            for x, y, norm, t in rows[n]:
                if norm > top:
                    continue
                counts["line comparisons"] += 1
                if (x*b-y*a) % odd == 0:
                    tags[norm][t] += 1
                    counts["memberships"] += 1
                    counts["nonunit"] += gcd(norm, odd) > 1
            groups.append((level, n, tags))
    return groups


def direct(groups, queries, counts):
    results = Counter()
    for level, n, tags in groups:
        for m, right in tags.items():
            for target in queries[level]:
                left = tags.get(target-2*m)
                if left:
                    for t, number in right.items():
                        results[level, target] += number*left[(t+n//2) % n]
                        counts["tag lookups"] += 1
    return results


def folded(groups, queries, counts):
    results = Counter()
    tables = {n: binomial_rows(n) for n in {size for _, size, _ in groups}}
    counts["table entries"] = sum(2*n*n for n in tables)
    for level, n, tags in groups:
        operands = {}
        for norm, weights in tags.items():
            operands[norm] = tuple(
                tuple(sum(number*table[t][i] for t, number in weights.items()) for i in range(n))
                for table in tables[n])
            counts["operand coordinates"] += 2*n
        for m, (_, right) in operands.items():
            for target in queries[level]:
                other = operands.get(target-2*m)
                if other:
                    results[level, target] += sum(x*y for x, y in zip(other[0], right))
                    counts["integer pair products"] += n
    return results


def recover():
    start = process_time()
    queries = defaultdict(set)
    cases = list(norm_cases())
    for a, spacing, slots in cases:
        for t in slots:
            queries[spacing*t//2].add(a)
    counts = Counter()
    groups = build_groups(queries, counts)
    built = process_time()
    values = folded(groups, queries, counts)
    multiplied = process_time()
    assert values == direct(groups, queries, counts)
    compared = process_time()
    answers = {}
    for a, spacing, slots in cases:
        for t in reversed(slots):
            value = values[spacing*t//2, a]
            for u in range(3*t, slots.stop, 2*t):
                value -= answers[a, spacing, u]
                counts["subtractions"] += 1
            answers[a, spacing, t] = value
    finished = process_time()
    for (a, spacing, t), answer in answers.items():
        assert answer == len(theta(a*a-2*(spacing*t)**2))
    assert len(answers) == 526 and sum(answers.values()) == 405
    print("Levels, groups, labels, counts", len(queries), len(groups), len(answers), dict(counts))
    print("Build, folded, direct, inversion, reference CPU", built-start, multiplied-built,
          compared-multiplied, finished-compared, process_time()-finished)


if __name__ == "__main__":
    start = process_time()
    recover()
    invariant_checks()
    pair_checks()
    print("Total CPU", process_time()-start)

