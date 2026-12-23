"""Deleted Euler coefficient registers and exact counts of four-term aliases."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, prod
from time import process_time

import numpy as np

from prime_norm_half_fiber import euler7
from prime_norm_half_rounds import L, PAIR, U
from prime_norm_prefix_rank import crt
from prime_norm_shared_phase import net
from primitive import divide, multiply
from structure import primes_through


SINGLE = (3, 5, 7, 11, 13, 19)
FULL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
WIDTH = 2**22-1


def next_power(x):
    return 1 << (max(1, x)-1).bit_length()


def max_order(budget):
    # DP keys are the total degree and count of distinct odd prime powers.
    best = {(0, 0): 1}
    for p in primes_through(budget):
        if p == 2:
            continue
        old = best.copy()
        q = p
        while q <= budget:
            for (cost, count), order in old.items():
                if cost+q <= budget:
                    key = (cost+q, count+1)
                    best[key] = max(best.get(key, 0), order*q)
            q *= p
    return max(order*next_power(count+budget-cost) for (cost, count), order in best.items())


def denominator(odd, m):
    assert m >= len(odd)
    poly = 1
    for q in odd+(1,)*(m-len(odd)):
        poly ^= poly << q
    return poly


def tag_power(index, divisor):
    value, term = 1, 2
    while index:
        if index & 1:
            value = divide(multiply(value, term), divisor)[1]
        index >>= 1
        term = divide(multiply(term, term), divisor)[1]
    return value


def columns(divisor, n):
    # The direct lag vector and polynomial residue differ by a fixed basis change.
    d = divisor.bit_length()-1
    state = 1
    out = []
    for _ in range(n):
        out.append(state)
        state <<= 1
        if state >> d:
            state ^= divisor
    return out


def registers():
    stats = Counter()
    for bits, m in ((21, 6), (22, 9)):
        divisor = denominator(SINGLE, m)
        degree = divisor.bit_length()-1
        width = 2**bits-1
        order = next_power(m)*prod(SINGLE)
        assert tag_power(order, divisor) == 1
        assert all(tag_power(order//p, divisor) != 1 for p in SINGLE+(2,))
        assert max_order(degree-1) < width <= order == max_order(degree)
        print("singletons", bits, degree, max_order(degree-1), order)
    # Direct ordinary positive counts via the small norm table.
    for odd, m in (((3, 5), 2), ((3, 5), 4), ((5, 7), 4), ((3, 5, 7), 3)):
        divisor = denominator(odd, m)
        d = divisor.bit_length()-1
        slots = 35
        terms = columns(divisor, slots)
        for delta in (5, 8, 11):
            step = 20*delta
            last = 5+step*slots
            counts = Counter()
            for x in range(1, isqrt((24*last+7)//4)+1):
                for y in range(1, isqrt((24*last+7-4*x*x)//3)+1):
                    counts[4*x*x+3*y*y] += 1
            original = euler7(last)
            altered = original.copy()
            missing = original.copy()
            for j, q in enumerate(odd+(1,)*(m-len(odd))):
                for i in range(q*step, last+1):
                    altered[i] ^= altered[i-q*step]
                    if j:
                        missing[i] ^= missing[i-q*step]
            for a in range(delta):
                endpoint = 5+20*a+step*(slots-1)
                expected = 0
                for t, tag in enumerate(terms):
                    label = 24*(endpoint-t*step)+7
                    if counts[label] % 2:
                        expected ^= tag
                    stats["norm slots"] += 1
                for tape, offset, name in ((altered, 0, "exact"), (missing, 0, "missing"),
                                           (altered, -1, "index")):
                    lag = sum(tape[endpoint+offset-j*step] << j for j in range(d))
                    # If r_t = T^t mod D, the j-th lag is [T^(t-j)] 1/D.
                    # D is reciprocal, so the j-th basis vector is its top j+1 bits.
                    recovered = 0
                    for j in range(d):
                        if lag >> j & 1:
                            recovered ^= divisor >> (d-j)
                    if name == "exact":
                        assert recovered == expected
                    stats[name] += recovered != expected or name == "exact"
    assert stats["missing"] and stats["index"]
    print("registers", dict(stats))


def partitions(odd):
    """Unordered partitions, using the first prime power to orient the pair."""
    for choices in product((0, 1), repeat=len(odd)-1):
        u = odd[0]*prod(q for q, take in zip(odd[1:], choices) if take)
        yield u, prod(odd)//u


def staircase(m):
    """Minimal power-of-two pairs with sum at least m."""
    a = 1
    previous = None
    while True:
        b = next_power(m-a)
        if previous != b:
            yield a, b
        if b == 1:
            break
        a *= 2
        previous = b


def first_collision(odd, m):
    return min(a*u+b*v for u, v in partitions(odd) for a, b in staircase(m))


def weighted_lattice(n, a, b):
    # Sum n-x-y over positive multiples x of a, y of b and x+y<n.
    if a < b:
        a, b = b, a
    total = 0
    for remaining in range(n-a, b, -a):
        terms = (remaining-1)//b
        total += terms*remaining-b*terms*(terms+1)//2
    return total


def rectangles(n, odd, m):
    # At each q impose [q|v]+[q|w]-[q|v and q|w].
    total = 0
    steps = list(staircase(m))
    for assignment in product((0, 1, 2), repeat=len(odd)):
        u = prod(q for q, j in zip(odd, assignment) if j != 1)
        v = prod(q for q, j in zip(odd, assignment) if j != 0)
        signed = (-1)**assignment.count(2)
        previous = None
        for a, b in steps:
            total += signed*weighted_lattice(n, a*u, b*v)
            if previous:
                total -= signed*weighted_lattice(n, a*u, previous*v)
            previous = b
    # Drop the diagonal before identifying the two orientations.
    stride = prod(odd)*next_power((m+1)//2)
    total -= sum(range(n-2*stride, 0, -2*stride))
    assert total % 2 == 0
    return total//2


def skew(n, odd, m, gaps=None):
    """Every odd factor divides at least two of 0<u<v<w, with v+w<n."""
    total = shapes = 0
    modulus = prod(odd)
    for assignment in product(range(3), repeat=len(odd)):
        excluded = [prod(q for q, j in zip(odd, assignment) if j == i) for i in range(3)]
        su, sv, sw = [modulus//d for d in excluded]
        if su >= n//2 or sv >= n//2 or sw >= n-1:
            continue
        for v in range((su//sv+1)*sv, (n+1)//2, sv):
            # Ties with all three divisible go to the first group.
            if any(v % q == 0 for q, j in zip(odd, assignment) if j == 1):
                continue
            for w in range((v//sw+1)*sw, n-v, sw):
                if any(w % q == 0 for q, j in zip(odd, assignment) if j == 2):
                    continue
                for u in range(su, v, su):
                    a, b, c = sorted((u & -u, v & -v, w & -w))
                    order = a+b if b < c else 2*b
                    if order >= m:
                        shapes += 2
                        total += 2*(n-v-w)
                        if gaps is not None:
                            gaps.append((v+u, w-v, v-u))
                            gaps.append((v-u, w-v, v+u))
    return total, shapes


def lost_pairs(n, odd, m, rectangles_only=False):
    # For each separation l, merge a lost suffix and the centered intervals.
    suffix = np.full(n, n, np.int32)
    center = np.full(n, n, np.int32)
    for a, b in partitions(odd):
        for u, v in staircase(m):
            step, other = a*u, b*v
            np.minimum(suffix[step::step], other, out=suffix[step::step])
            np.minimum(suffix[other::other], step, out=suffix[other::other])
        # For each multiple of the larger modulus, generate only compatible partners.
        a, b = max(a, b), min(a, b)
        for x in range(a, n-b, a):
            stride = b*next_power(m-(x & -x))
            if stride >= n-x:
                continue
            y = np.arange(stride, n-x, stride, dtype=np.int32)
            lengths = np.abs(x-y)
            np.minimum.at(center, lengths, np.minimum(x, y))
    # The physical range is shorter than the odd product. For tiny tests,
    # equal sides are not a valid rectangle and must not contribute a suffix.
    if prod(odd) < n:
        for length in range(prod(odd), n, prod(odd)):
            if suffix[length] == length:
                suffix[length] = 2*length
    gaps = []
    if not rectangles_only:
        skew(n, odd, m, gaps)
    interior = {}
    for x, y, z in gaps:
        suffix[z] = min(suffix[z], x+y)
        suffix[y+z] = min(suffix[y+z], x)
        interior.setdefault(y, []).append((x, n-y-z))
    missed = 0
    for start in range(1, n, 16384):
        end = min(n, start+16384)
        extent = n-np.arange(start, end, dtype=np.int32)
        edge = np.minimum(extent, suffix[start:end])
        middle = center[start:end]
        missed += int(np.sum(extent-edge+np.maximum(0, np.minimum(edge, extent-middle)-middle)))
    for length, intervals in interior.items():
        extent = n-length
        edge = min(extent, int(suffix[length]))
        mid = int(center[length])
        intervals.extend(((edge, extent), (mid, extent-mid)))
        missed -= extent-edge+max(0, min(edge, extent-mid)-mid)
        last = 0
        for left, right in sorted(intervals):
            missed += max(0, right-max(last, left))
            last = max(last, right)
    return missed


def check_toys():
    stats = Counter()
    for odd in ((3,), (5,), (3, 5), (3, 7), (9, 5), (3, 5, 7)):
        for m in range(max(2, len(odd)), 11):
            divisor = denominator(odd, m)
            n_max = min(128, next_power(m)*prod(odd))
            tags = columns(divisor, n_max)
            assert len(set(tags)) == n_max
            for n in sorted({7, 11, n_max//2, n_max-1, n_max}):
                if n > n_max:
                    continue
                classes = Counter(tags[x] ^ tags[y] for x, y in combinations(range(n), 2))
                aliases = sum(comb(count, 2) for count in classes.values())
                missed = comb(n, 2)-len(classes)
                rect = rectangles(n, odd, m)
                extra, shapes = skew(n, odd, m)
                assert aliases == 3*(rect+extra)
                assert (aliases == 0) == (first_collision(odd, m) >= n)
                assert missed <= aliases
                assert missed == lost_pairs(n, odd, m)
                stats["cases"] += 1
                stats["translated"] += rect+extra
                stats["lost"] += missed
                stats["skew"] += extra
                stats["translations matter"] += extra > shapes
                stats["dyadic matters"] += rectangles(n, odd, 2) != rect
    assert all(stats.values())
    print("toy pairs", dict(stats))


def tables(pair, periods):
    x, y = pair
    return tuple(tuple(sorted((x % q, y % q))) if x % q != y % q else () for q in periods)


def earliest(tape, periods, n, one_sign=False, ignore_hidden=False):
    visible = [q for q, entries in zip(periods, tape) if entries]
    pairs = [entries for entries in tape if entries]
    hidden = 1 if ignore_hidden else prod(periods)//prod(visible)
    if not pairs or hidden >= n:
        return None
    visible_product = prod(visible)
    residue = crt([x+y for x, y in pairs], visible)
    deltas = [(y-x)*pow(hidden, -1, q) for (x, y), q in zip(pairs, visible)]
    best = None
    for signs in product((1,) if one_sign else (-1, 1), repeat=len(visible)):
        diff = hidden*crt([d*s for d, s in zip(deltas, signs)], visible)
        if not 0 < diff < n:
            continue
        total = diff+(residue-diff) % visible_product
        if (total-diff) % 2:
            if visible_product % 2 == 0:
                continue
            total += visible_product
        # An even visible modulus loses one bit on adding and subtracting.
        # Check both possible lifts before retaining the earliest true pair.
        for candidate in (total, total+visible_product):
            if (candidate-diff) % 2:
                continue
            left = (candidate-diff)//2
            trial = (left, left+diff)
            if trial[1] < n and tables(trial, periods) == tape:
                best = min(best, trial) if best is not None else trial
                break
    return best


def decoder():
    stats = Counter()
    for periods in ((2, 3, 5), (4, 3, 5, 7), (8, 3, 5)):
        n = min(prod(periods), 73)
        lookup = {}
        for pair in combinations(range(n), 2):
            lookup.setdefault(tables(pair, periods), pair)
        for tape, correct in lookup.items():
            assert earliest(tape, periods, n) == correct
            stats["syndromes"] += 1
            stats["one sign"] += earliest(tape, periods, n, one_sign=True) != correct
            stats["hidden omitted"] += earliest(tape, periods, n, ignore_hidden=True) != correct
    periods = (8,)+FULL[:8]
    divisor = denominator(FULL[:8], 8)
    for x, y in combinations((0, 1, 3, 8, 19, 323, 2026, WIDTH//2, WIDTH-2, WIDTH-1), 2):
        word = tag_power(x, divisor) ^ tag_power(y, divisor)
        decoded = []
        for q in periods:
            polynomial = divide(word, 1+(1 << q))[1]
            decoded.append(tuple(i for i in range(q) if polynomial >> i & 1))
        assert tuple(decoded) == tables((x, y), periods)
        answer = earliest(tuple(decoded), periods, WIDTH)
        assert answer <= (x, y) and tables(answer, periods) == tuple(decoded)
        stats["polynomial pairs"] += 1
    start = process_time()
    for mask in range(1, 2**len(periods)):
        hidden = prod(q for i, q in enumerate(periods) if not mask >> i & 1)
        if hidden >= WIDTH:
            continue
        for x in (0, WIDTH-hidden-1):
            pair = (x, x+hidden)
            tape = tables(pair, periods)
            answer = earliest(tape, periods, WIDTH)
            assert answer <= pair and tables(answer, periods) == tape
            stats["physical"] += 1
    assert all(stats.values())
    print("decoder", dict(stats), "physical CPU", round(process_time()-start, 5))


def sharpened():
    n = WIDTH
    for count in (7, 8):
        lost = lost_pairs(n, FULL[:count], count, rectangles_only=count == 7)
        debit = F(lost, L**2)*PAIR
        floor = net(n, 2, 2)-(2-n*U/L)*debit-F(".004")
        print("earliest", count, "rectangle control" if count == 7 else "exact", lost,
              float(debit), float(floor))
        if count == 8:
            assert lost == 1_623_277_942_421 and floor > F(".52")
        else:
            assert floor < F(".40")


def schedules():
    for bits, start in ((21, 3), (22, 9)):
        n = 2**bits-1
        odd = (start,)+FULL[1:]
        m = len(odd)
        span = first_collision(odd, m)
        assert 16*prod(odd) > (n-1)**2//4 and span >= n
        assert tag_power(16*prod(odd), denominator(odd, m)) == 1
        print("guaranteed pair", bits, sum(odd), span)
    n = WIDTH
    ideal = net(n, 2, 2)
    for first, extra in product((3, 9), (0, 2)):
        odd = (first,)+FULL[1:8]
        m = len(odd)+extra
        d = sum(odd)+extra
        assert next_power(m)*prod(odd) >= n
        rect = rectangles(n, odd, m)
        other, shapes = skew(n, odd, m)
        loss = F(3*(rect+other), L**2)*PAIR
        u = n*U/L
        result = ideal-(2-u)*loss-F(".004")
        print("relaxed", d, rect, other, shapes, float(loss), float(result))
        if d == 106:
            assert result > F(".54")


if __name__ == "__main__":
    registers()
    check_toys()
    schedules()
    decoder()
    sharpened()
