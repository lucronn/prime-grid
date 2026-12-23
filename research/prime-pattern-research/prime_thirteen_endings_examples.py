"""Short five-digit proof, minimum examples and the hardest archived lines."""
from collections import Counter
from itertools import combinations

from prime_thirteen_center_windows import LINE, runs, signed
from prime_thirteen_endings_check import normalized

# Each entry covers the indicated residues modulo 25 and the reflected
# selection covers their negatives. Row numbers start at one.
PAIRS = [
    ((0, 2, 5, 7, 10, 12, 15, 17, 20, 22), (5, 6, 7, 8), (1, 2, 10, 13)),
    ((1,), (5, 7, 10), (1, 8, 13)),
    ((4,), (2, 7, 11), (3, 4, 13)),
    ((6,), (4, 6, 7, 11), (2, 5, 8, 13)),
    ((9,), (5, 7, 10), (3, 6, 13)),
    ((11,), (5, 7, 9, 10), (3, 4, 11, 13)),
]


def totals(line, rows):
    return tuple(sum(line[i-1]**power for i in rows) for power in (1, 2, 3))


def cover():
    covered = set()
    for residues, left, right in PAIRS:
        assert 7 in left and 7 not in right and not set(left) & set(right)
        assert len(left) == len(right) <= 4 and sum(left) == sum(right)
        delta = [sum((i-7)**j for i in left)-sum((i-7)**j for i in right) for j in (2, 3)]
        y, z = delta
        print(left, right, "square, cube", y, z)
        assert y % 10 == z % 2 == 0
        for t in residues:
            # Divide by 1000 and test all four lifts of t modulo 100.
            assert all((3*(y//10)*u*u + z*u**3) % 100 == 0 for u in range(t, 100, 25))
            covered.update((t, -t % 25))
    assert covered == set(range(25))
    for group in PAIRS[1][1:]:
        print("Saved", group, totals(LINE, group))
    for t in (1, 7):
        synthetic = tuple(100001 + 10*t*i for i in range(-6, 7))
        assert normalized(synthetic, 5) == t
        print("At t", t, "smallest pair", small_pair(synthetic))


def small_pair(line):
    """Check all equal-size disjoint pairs up to the first witness."""
    other = tuple(i for i in range(1, 14) if i != 7)
    for length in range(1, 5):
        right = {}
        for part in combinations(other, length):
            right.setdefault(totals(line, part)[2] % 100000, []).append(part)
        for part in combinations(other, length-1):
            left = tuple(sorted(part+(7,)))
            ending = totals(line, left)[2] % 100000
            for second in right.get(ending, []):
                if not set(left) & set(second):
                    return left, second, ending
    raise AssertionError("cover violated")


def widths(line):
    totals = [0]
    for p in line:
        totals += [v + p**3 for v in totals]
    center = None
    for k in range(6, len(str(totals[-1]))+1):
        mod = 10**k
        off = {v % mod for m,v in enumerate(totals) if not m & 64}
        on = {v % mod for m,v in enumerate(totals) if m & 64}
        if off & on:
            continue
        if center is None:
            center = k
        if len(off)+len(on) == 8128:
            return center, k
    raise AssertionError("exact cube separation failed")


def check_extreme(line, k):
    before, after = 10**(k-1), 10**k
    left = signed(line[:6])
    right = signed(line[7:])
    centered = [v + line[6]**3 for v in left]
    required = {-v % after for v in right}
    assert not any(v % after in required for v in centered)
    # The independent signed() routine appends two entries per previous
    # result at each step, so reconstruct the signs in that order.
    def decoded():
        words = [()]
        for _ in range(6):
            words = [w+(0,) for w in words] + [w+(s,) for w in words for s in (1, -1)]
        return words

    words = decoded()
    for values, sums in ((line[:6], left), (line[7:], right)):
        assert all(sum(s*p**3 for s,p in zip(w, values)) == v for w,v in zip(words, sums))
    lookup = {}
    for w,v in zip(words, right):
        lookup.setdefault(-v % before, []).append(w)
    candidates = (w+(1,)+r for w,v in zip(words, centered) for r in lookup.get(v % before, []))
    best = max(candidates, key=lambda w:w.count(0))
    groups = [tuple(i for i,s in enumerate(best, 1) if s == sign) for sign in (1, -1)]
    a, b = (totals(line, g) for g in groups)
    assert (a[2]-b[2]) % before == 0 and (a[2]-b[2]) % after
    return groups, a, b


def main():
    cover()
    windows = [line for panel in runs() for line in panel]
    print("Saved smallest", small_pair(LINE))
    for line in windows:
        pair = small_pair(line)
        if len(pair[0]) == 4:
            print("Needs four", line[0], line[1]-line[0], normalized(line, 5), pair)
            break
    else:
        raise AssertionError("no four-row example")
    counts = {line: widths(line) for line in windows}
    print("Center, all", sorted(Counter(counts.values()).items()))
    for j in (0, 1):
        print("Marginal", j, sorted(Counter(v[j] for v in counts.values()).items()))
    largest = max(v[0] for v in counts.values())
    assert sum(k == largest for k, _ in counts.values()) == 1
    for line, (k, _) in counts.items():
        if k == largest:
            c, d = line[6], line[1]-line[0]
            groups, a, b = check_extreme(line, k)
            assert a[2]-b[2] == -120*d*d*(2*c+d)
            print("Hardest", k, line[0], d, groups, a, b)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    main()
