"""Finite comparisons across the common-offset rectangle."""

from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random
from time import process_time

from flint import arb, ctx

from quadratic_line_cubes import B, INDEX_BITS
from quadratic_line_triple_sum import split_mass


ROW_BITS = 22*1_895_195
WORD_BITS = ROW_BITS+1
ROUNDS = WORD_BITS.bit_length()


def median_order(rank, insertion, size):
    lo, hi = 0, size
    while hi-lo > 1:
        mid = (lo+hi)//2
        side, other = rank >= mid, insertion >= mid
        if side != other:
            return not side
        if side:
            lo = mid
        else:
            hi = mid
    return rank < insertion


def order_tests():
    checks = tie_errors = 0
    tables = list(product(range(3), repeat=4))
    for row, col, weak in product(tables, tables, (False, True)):
        indices = sorted(range(4), key=row.__getitem__)
        values = sorted(row)
        for y in col:
            cut = (bisect_right if weak else bisect_left)(values, y)
            for rank, i in enumerate(indices):
                truth = row[i] <= y if weak else row[i] < y
                assert median_order(rank, cut, 4) == truth
                tie_errors += (rank < bisect_left(values, y)) != truth
                checks += 1
    assert tie_errors
    overflow = 0
    for terms in product(range(-4, 4), repeat=4):
        value = sum(terms)
        assert 0 <= value+16 < 32
        clipped = (value+4) % 8-4
        overflow += (clipped < 0) != (value < 0)
    assert overflow
    print("Order comparisons, bad tie rules, overflowing signs", checks, tie_errors, overflow)


def adaptive_tests():
    rng = Random(20261218)
    checks = leaves = errors = 0
    for _ in range(64):
        tree = {node: ([rng.randrange(5) for _ in range(16)],
                       [rng.randrange(5) for _ in range(4)], rng.randrange(2))
                for node in range(1, 8)}
        for depth, budget in product(range(1, 4), range(1, 5)):
            transcripts = {}
            for x, y in product(range(16), range(4)):
                node = truth = 1
                rows = list(range(16))
                log = []
                for _ in range(budget):
                    if node >= 1 << depth:
                        break
                    left, right, weak = tree[node]
                    rows.sort(key=lambda i: (left[i], i))
                    mid = len(rows)//2
                    side = int(x in rows[mid:])
                    column = sum(left[i] < right[y] or (weak and left[i] == right[y])
                                 for i in rows) >= mid
                    resolved = int(side != column)
                    log.extend((side, resolved))
                    rows = rows[mid:] if side else rows[:mid]
                    if resolved:
                        node = 2*node+(1-side)
                        truth = 2*truth+int(left[x] <= right[y] if weak else left[x] < right[y])
                        assert node == truth
                transcripts.setdefault(tuple(log), set()).add((x, y))
                checks += 1
            timeout = 0
            for log, points in transcripts.items():
                xs, ys = map(set, zip(*points))
                assert len(xs)*len(ys) == len(points)
                leaves += 1
                if sum(log[1::2]) < depth:
                    timeout += len(points)
            assert timeout*2**budget == 64*sum(comb(budget, j) for j in range(depth))
            errors += timeout
    # At cut zero, reusing the original row split always asks the same failed bit.
    stale = sum(all((x >= 8) == (0 >= 8) for _ in range(4)) for x in range(16))
    assert stale == 8 > 16//2**4
    print("Adaptive inputs, rectangular transcripts, timeouts, stale survivors", checks, leaves, errors, stale)


def padded_splits():
    splits = bad = 0
    for initial, mask in product(range(1, 16), range(16)):
        rows = [(x, r) for x in range(4) if initial >> x & 1 for r in range(8)]
        bad += initial.bit_count() % 2
        active = [rows]
        for bits in (3, 2, 1):
            next_states = []
            for candidates in active:
                ordered = sorted(candidates, key=lambda pair: (pair[0] ^ bits, pair))
                mid = len(ordered)//2
                assert 2*mid == len(ordered)
                splits += 1
                for half in (ordered[:mid], ordered[mid:]):
                    for x in range(4):
                        assert sum(i == x for i, _ in half) % (1 << (bits-1)) == 0
                    for sign in (0, 1):
                        kept = [pair for pair in half if mask >> pair[0] & 1 == sign]
                        if kept:
                            next_states.append(kept)
            active = next_states
        assert sum(map(len, active)) == len(rows)
    assert bad
    print("Padded splits, initially unbalanced without padding", splits, bad)


def inner_product():
    matrix = [[(-1)**((x & y).bit_count()) for y in range(8)] for x in range(4)]
    for i, j in product(range(4), repeat=2):
        assert sum(a*b for a, b in zip(matrix[i], matrix[j])) == 8*(i == j)
    for rows, cols in product(range(16), range(256)):
        total = sum(matrix[x][y] for x in range(4) if rows >> x & 1
                    for y in range(8) if cols >> y & 1)
        assert total*total <= 8*rows.bit_count()*cols.bit_count()
    print("Inner-product rectangles, negative correlation exponent",
          16*256, (ROW_BITS-12_999_872)//2)


def rank_two():
    vectors = list(product(range(-2, 3), repeat=2))
    nonzero = [v for v in vectors if v != (0, 0)]
    t = next(j for j in range(2*len(nonzero)+1)
             if all((a+j*b)*(b-j*a) != 0 for a, b in nonzero))
    wrong = total = 0
    for (a, b), (c, d), weak in product(vectors, vectors, (False, True)):
        inner = a*c+b*d
        truth = inner <= 0 if weak else inner < 0
        first, last = a+t*b, d-t*c
        if first and last:
            x, y = Q(b, first), Q(-c, last)
            wrong += (x <= y if weak else x < y) != truth
            if first*last < 0:
                x, y = y, x
            answer = x <= y if weak else x < y
        else:
            answer = weak
        assert answer == truth
        total += 1
    assert wrong
    print("Two-dimensional thresholds, shear, missing sign errors", total, t, wrong)


def fingerprints():
    # Two base-four digits, a field of seven elements and two binary parity masks.
    def images(x, seed):
        return ((x % 4)+seed*(x//4)) % 7

    collisions = {}
    for x, y in product(range(16), repeat=2):
        codes = [images(x, r) ^ images(y, r) for r in range(8)]
        matches = sum(not ((s & z).bit_count() % 2 or (t & z).bit_count() % 2)
                      for z, s, t in product(codes, range(8), range(8)))
        collisions[x, y] = Q(matches, 512)
        if x != y:
            assert codes.count(0) <= 2 and collisions[x, y] <= Q(1, 2)

    def error(x, y, lo, hi):
        if hi-lo == 1:
            answer = hi <= 4 and not (x >> (4-hi) & 1)
            return int(answer != (x < y))
        mid = (lo+hi)//2
        eq = collisions[x >> (4-mid), y >> (4-mid)]
        return eq*error(x, y, mid, hi)+(1-eq)*error(x, y, lo, mid)

    # First incorrect test on the true path requires a false equality.
    worst = Q(0)
    for x, y in product(range(16), repeat=2):
        lo, hi = 0, 5
        debit = Q(0)
        while hi-lo > 1:
            mid = (lo+hi)//2
            a, b = x >> (4-mid), y >> (4-mid)
            if a == b:
                lo = mid
            else:
                debit += collisions[a, b]
                hi = mid
        probability = error(x, y, 0, 5)
        assert probability <= debit
        worst = max(worst, probability)
    assert worst
    print("Hashed input pairs, seed triples, worst comparison error", len(collisions), 512, worst)


def limits():
    assert INDEX_BITS-ROW_BITS == 41_694_318 and ROUNDS == 26
    # Lucas-Lehmer certificate for the field used by the polynomial fingerprint.
    modulus = 2**61-1
    u = 4
    for _ in range(59):
        u = (u*u-2) % modulus
    assert u == 0
    for bits in (160, 1024):
        mu = arb("9.636613")/(arb(".3115")*(10_000_000-20)*arb(2).log())
        mu *= (split_mass(bits)[1]/(1-arb(2)/B)).exp()
        bound = mu*(1+7*arb(2)**-12)
        if bits == 160:
            assert bound < arb(".000028645")
        else:
            assert 23*86 <= 2*bits-24
        print("Exact comparison bit budget and cap", 2*bits-24, bound.str(13))

    for bits, base, counts, messages, masks in (
        (296, ".000028645", (23, 23, 23), 0, 0),
        (5_399_976, ".483478", (1_347_500, 898_000, 674_000), 8000, 24),
        (12_999_872, ".48537", (3_246_000, 2_164_000, 1_623_000), 18_000, 26),
    ):
        for sign_bits, count in zip((0, 2, 4), counts):
            rounds = (bits-sign_bits*count)//2
            assert rounds < ROW_BITS and rounds > 2*count
            tail = (-arb(2)*(arb(rounds)/2-count+1)**2/rounds).exp()
            result = arb(base)+tail
            assert result < arb(".5")
            print("Bits, signs, comparisons, rounds, timeout cap, success cap",
                  bits, sign_bits, count, rounds, tail.str(10), result.str(13))
        if messages:
            sent = messages*(ROUNDS*(masks+1)+1)
            random_bits = messages*ROUNDS*61*(masks+1)
            chunks = (WORD_BITS+59)//60
            error = messages*ROUNDS*(Q(1, 2**masks)+Q(chunks, 2**61))
            assert sent <= bits and Q(base)+error < Q(1, 2)
            print("Quantized count, fingerprint count, sent and public bits, error, success cap",
                  bits//86, messages, sent, random_bits, float(error), float(Q(base)+error))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    order_tests()
    adaptive_tests()
    padded_splits()
    inner_product()
    rank_two()
    fingerprints()
    with ctx.workprec(100):
        limits()
    print("Process seconds", process_time()-start)
