"""Balanced aggregate variation on ordinary multiplier powers."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb

from structure import primes_through, progression_primes


L = 1 << 22
P = 167_772_161
X = [p for p in primes_through(444557) if p >= 409237]
Y = [i for i in range(96509, 104804, 2) if i % 3]
LO, HI = X[0]*Y[0], X[-1]*Y[-1]
CENTER = 1024


def prefix(a, direction):
    classes = defaultdict(set)
    for j in range(1, 1025):
        k = (1 << 44)+direction*(j << a)
        lift = pow(k, L, P*P)
        classes[lift % P].add(lift)
        if len(classes) == 40 and all(len(group) >= 2 for group in classes.values()):
            return j
    raise AssertionError("no complete prefix")


def edges():
    assert len(X) == len(Y) == 2766
    best_single = best_edge = 0
    for a in range(1, 35):
        u = 1 << (44-a)
        plus, minus = prefix(a, 1), prefix(a, -1)
        high = [len(Y)-bisect_right(Y, HI*u//(x*(u+plus))) for x in X]
        low = [bisect_right(Y, (LO*u-1)//(x*(u-minus))) for x in X]
        if max(sum(high), sum(low)) == 1:
            best_single = a
        if not any(high[:-1]) and not any(low[1:]):
            best_edge = a
        if 18 <= a <= 24 or a == 34:
            print("Stride, plus, minus, upper and lower forbidden, rows",
                  a, plus, minus, sum(high), sum(low), sum(map(bool, high)), sum(map(bool, low)))
    assert best_single >= 19
    print("Largest single, single row", best_single, best_edge)


def character_min(n, s):
    # Direct coefficient of (1-z)^s (1+z)^(n-s), including the unpaired sign.
    pairs = min(s, n-s)
    signed = choose = 1
    floor = F(1)
    for k in range(1, n+1):
        if k % 2 == 0:
            signed *= -(pairs-k//2+1)
            signed //= k//2
        choose = choose*(n-k+1)//k
        value = signed if k % 2 == 0 else (n-2*s)*signed
        floor = min(floor, F(choose-value, 2*choose))
        if n <= 14:
            count = sum((-1)**j*comb(s, j)*comb(n-s, k-j) for j in range(k+1))
            assert count == value
    return floor


def parity_tests():
    for m in (1, 3, 5, 7, 1383):
        restricted = character_min(2*m-1, m)
        ordinary = character_min(2*m, m)
        if m > 1:
            assert restricted == ordinary == F(m-1, 2*m-1)
    assert restricted*ordinary/2 > F(".12")
    print("Slice probability, paid row exclusion", restricted, float(restricted*ordinary/2))
    for n, take in ((2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (4, 3), (6, 3)):
        # The forbidden row contributes nothing. Pack the draws into bit lanes.
        height, width = min(4, n-1), min(4, n)
        cells = [0]*(height*width)
        draws = 0
        for rows in combinations(range(n-1), take):
            for cols in combinations(range(n), take):
                for i in rows:
                    for j in cols:
                        if i < height and j < width:
                            cells[i*width+j] |= 1 << draws
                draws += 1
        hits = 0
        floor = draws
        for step in range(1, 1 << len(cells)):
            hits ^= cells[(step & -step).bit_length()-1]
            floor = min(hits.bit_count(), floor)
        if take == 1:
            assert floor == 1
        elif n == 6:
            assert F(floor, draws) == F(4, 25)
        else:
            assert floor == 0
        print("Restricted size, chosen, minimum, draws", n, take, floor, draws)
    # An odd half drawn from 6 coordinates can miss two fixed bits together.
    assert ((0b11 & 0b111).bit_count() % 2) == 0
    assert ((0b11 & 0b10101).bit_count() % 2) == 1
    # A forced included row can make the restricted rule identically zero.
    assert all(sum(i != 0 for i in rows) % 2 == 0
               for rows in combinations(range(6), 3) if 0 in rows)


def nearest(p):
    by_class = defaultdict(list)
    for sign in (1, -1):
        seen = set()
        for j in range(1, CENTER):
            m = CENTER+sign*j
            if LO*m > HI*CENTER or HI*m < LO*CENTER:
                break
            target = -pow(m << 34, -L, p) % p
            if target not in seen:
                by_class[target].append(m)
                seen.add(target)
    return by_class


def first_pass():
    """Group both axes before traversing the 40 by 40 residue-class board."""
    xs, ys = defaultdict(list), defaultdict(list)
    for x in X:
        xs[pow(x, L, P)].append(x)
    for y in Y:
        ys[pow(y, L, P)].append(y)
    assert len(xs) == len(ys) == 40
    q = P*P
    left = {x: pow(x, -L, q) for x in X}
    right = defaultdict(list)
    for y in Y:
        right[pow(y, L, q)].append(y)
    targets = nearest(P)
    inverses = {m: -pow(m << 34, -L, q) % q for options in targets.values() for m in options}
    missed = []
    visited = 0
    collisions = 0
    for a, rows in xs.items():
        for b, cols in ys.items():
            options = targets[a*b % P]
            visited += len(rows)*len(cols)
            low, high = 0, HI+1
            for m in options:
                if m > CENTER:
                    low = HI*CENTER//m
                else:
                    high = (LO*CENTER+m-1)//m
            for x in rows:
                start = bisect_right(cols, low//x)
                stop = bisect_left(cols, (high+x-1)//x)
                missed.extend(x*y for y in cols[start:stop])
                for m in options:
                    for y in right.get(inverses[m]*left[x] % q, ()):
                        d = x*y
                        if LO*CENTER <= d*m <= HI*CENTER:
                            collisions += 1
                            if not any(LO*CENTER <= d*r <= HI*CENTER and
                                       (pow(d*r << 34, L, q)+1) % q for r in options):
                                missed.append(d)
    assert visited == 2766**2
    print("Grouped first pass, collisions and uncovered", collisions, len(missed))
    return missed


def replay():
    primes = progression_primes(2*L, 1 << 32)
    assert len(primes) == 44 and primes[0] == P
    missing = first_pass()
    counts = [len(missing)]
    for p in primes[1:]:
        options = nearest(p)
        unresolved = []
        for d in missing:
            for m in options.get(pow(d, L, p), ()):
                if LO*CENTER <= d*m <= HI*CENTER:
                    residue = pow(d*m << 34, L, p*p)+1
                    assert residue % p == 0
                    if residue != p*p:
                        break
            else:
                unresolved.append(d)
        missing = unresolved
        counts.append(len(missing))
        if not missing:
            break
    print("Uncovered after each prime", counts)
    assert counts == [130706, 20832, 4887, 1433, 421, 187, 80, 33, 13, 5, 3, 3, 1, 0]


def singleton_check():
    # Reverse the sign/inversion axis in the endpoint study and retain duplicates.
    q = 35_184_414_031_873
    assert pow(5, (q-1)//2, q) == q-1
    assert (q-1) % (2*L) == 0 and (2*L)**2 > q
    labels = defaultdict(list)
    for x in X:
        labels[pow(x, L, q)].append(x)
    hits = [(x, y) for y in Y for x in labels.get(-pow(y << 44, -L, q) % q, ())]
    assert hits == [(423949, 100099)]
    base = 423949*100099 << 44
    quotient, remainder = divmod(pow(base, L, q*q)+1, q)
    assert remainder == 0 and quotient == 13_618_185_670_562
    assert q % 3 == 1 and pow(base, L, 3) == 1
    assert all(pow(base, L, p) != p-1 for p in progression_primes(2*L, 1 << 32))
    print("Endpoint singleton", hits, quotient)


def reached_arm():
    half = [sum(1 << j for j in ix) for ix in combinations(range(6), 3)]
    checks = 0
    for valid in (63, 31):
        draws = [z for z in half if z & valid == z]
        for r in range(1, valid+1):
            for d in range(1, valid+1):
                if not r & d:
                    continue
                hits = sum((z & r).bit_count() % 2 and (z & d).bit_count() % 2
                           for z in draws)
                assert 10*hits >= len(draws)
                checks += 1
    # Each bit represents a particular complementary row half and column half.
    lanes = [(z, y) for z in half for y in half]
    arms = [sum(1 << i for i, (z, y) in enumerate(lanes)
                if z >> (j//3) & 1 and y >> (j % 3) & 1) for j in range(6)]
    responses = [0]
    for mask in arms:
        responses += [value ^ mask for value in responses]
    tests = 0
    least = len(lanes)
    for target in range(1, 64):
        if target.bit_count() % 2 == 0:
            continue
        row = 0 if (target & 7).bit_count() % 2 else 1
        reach = sum(1 << i for i, (z, _) in enumerate(lanes) if z >> row & 1)
        assert reach.bit_count() == len(lanes)//2
        for j in range(3*row, 3*row+3):
            if not target >> j & 1:
                continue
            for axis in (0, 1):
                for excluded in range(6):
                    if excluded == (row, j % 3)[axis]:
                        continue
                    keep = sum(1 << i for i, pair in enumerate(lanes)
                               if not pair[axis] >> excluded & 1)
                    for diff, changed in enumerate(responses):
                        if diff >> j & 1:
                            hits = (reach & keep & changed).bit_count()
                            assert 25*hits >= reach.bit_count()
                            least = min(least, hits)
                            tests += 1
    # Two marks in a single column, both erased. On reaching the fallback
    # their two row indicators agree and its parity does not change.
    assert not any((z & 3).bit_count() % 2 and y & 1
                   for z, y in lanes if ((63 ^ z) & 3).bit_count() % 2 == 0)
    floor = (1-F(3, 2765))*F(1382, 2765)/4
    assert floor > F(".1247")
    print("Joint checks, conditional trials, minimum out of 200, floor", checks, tests,
          least, float(floor))


def edge_options(a):
    """Allowed steps if one boundary row or one boundary column is absent."""
    u = 1 << (44-a)
    for axis, values in enumerate((X, Y)):
        plus = u*(values[-1]-values[-2])//values[-2]
        minus = u*(values[1]-values[0])//values[1]
        for distance in range(1, plus+1):
            yield (u+distance) << a, axis, -1
        for distance in range(1, minus+1):
            yield (u-distance) << a, axis, 0


def edge_cover(a):
    options = list(edge_options(a))
    all_bits = (1 << len(Y))-1
    pending = {x: all_bits for x in X}
    stages = []
    for p in progression_primes(2*L, 1 << 32):
        mod = p*p
        by_first, by_second = defaultdict(int), defaultdict(int)
        for j, y in enumerate(Y):
            residue = pow(y, L, mod)
            by_first[residue % p] |= 1 << j
            by_second[residue] |= 1 << j
        # Merge repeated first-power classes. Use both boundary indices
        # explicitly on the exceptional rows and columns.
        lanes = {0: {}, 1: {}, -1: {}}
        for k, axis, banned in options:
            inverse = -pow(k, -L, mod) % mod
            mask = all_bits if axis == 0 else all_bits ^ (1 << (banned % len(Y)))
            for location, table in lanes.items():
                if axis == 0 and location == banned:
                    continue
                table[inverse] = table.get(inverse, 0) | mask
        for x in list(pending):
            active = pending[x]
            xi = pow(x, -L, mod)
            location = 0 if x == X[0] else -1 if x == X[-1] else 1
            for inverse, eligible in lanes[location].items():
                goal = inverse*xi % mod
                hits = active & eligible & by_first.get(goal % p, 0)
                if hits:
                    active ^= hits & ~by_second.get(goal, 0)
                    if not active:
                        break
            if active:
                pending[x] = active
            else:
                del pending[x]
        stages.append(sum(mask.bit_count() for mask in pending.values()))
        if not pending:
            break
    print("Edge cover, stride, options, uncovered", a, len(options), stages)
    for x, mask in list(pending.items())[:2]:
        y = Y[(mask & -mask).bit_length()-1]
        print("Uncovered sample", x, y)
        for k, axis, banned in options:
            if (x, y)[axis] == (X, Y)[axis][banned]:
                continue
            assert LO << 44 <= x*y*k <= HI << 44
            assert all(pow(x*y*k, L, p*p) % p != p-1 or pow(x*y*k, L, p*p) == p*p-1
                       for p in progression_primes(2*L, 1 << 32))
    if a == 24:
        assert stages[-1] == 169 and pending[X[0]].bit_count() == 6
        deeper(pending, options)
    else:
        assert not pending


def deeper(pending, options):
    remaining = []
    for x, mask in pending.items():
        while mask:
            bit = mask & -mask
            remaining.append((x, Y[bit.bit_length()-1]))
            mask ^= bit
    accepted = 0
    for p in progression_primes(2*L, 1 << 36):
        if p <= 1 << 32 or not any(pow(a, (p-1)//2, p) == p-1 for a in (3, 5, 7)):
            continue
        accepted += 1
        keys = defaultdict(list)
        for k, axis, banned in options:
            keys[-pow(k, -L, p) % p].append((k, axis, banned))
        uncovered = []
        for x, y in remaining:
            for k, axis, banned in keys.get(pow(x*y, L, p), ()):
                if (x, y)[axis] == (X, Y)[axis][banned]:
                    continue
                assert LO << 44 <= x*y*k <= HI << 44 and k % (1 << 24) == 0
                lifted = pow(x*y*k, L, p*p)+1
                assert lifted % p == 0
                if lifted != p*p:
                    break
            else:
                uncovered.append((x, y))
        remaining = uncovered
        if not remaining:
            break
    assert not remaining and accepted == 403 and p == 54911827969
    print("Extra primes, final guard, uncovered", accepted, p, len(remaining))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    edges()
    parity_tests()
    reached_arm()
    replay()
    singleton_check()
    edge_cover(23)
    edge_cover(24)
