"""Check balanced slice probabilities and optimize rectangular parity query visits."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, inf

from gfn_theta_compact_tree import capacity, pieces
from gfn_theta_rectangle_arms import CAP, RISK, SIDE, SURVIVORS, TARGET, UNIT, YEAR, fees
from gfn_theta_rectangle_arms_audit import upper_exp


HALF = SIDE // 2
TOTAL = SIDE**2


def half_characters(m):
    """Check normalized coefficients against the recurrence for balanced signs."""
    n = 2*m
    numerator, previous = 1, 0
    choose_n = choose_m = 1
    best = F(1)
    for k in range(n+1):
        if k % 2 == 0:
            assert numerator == (-1)**(k//2)*choose_m
            choose_m = choose_m*(m-k//2)//(k//2+1)
        else:
            assert numerator == 0
        if k:
            best = min(best, F(choose_n-numerator, 2*choose_n))
        if m <= 7:
            fixed = (1 << k)-1
            sign = sum((-1)**(mask & fixed).bit_count()
                       for mask in subsets(n, m))
            assert sign*choose_n == numerator*comb(n, m)
        term = -(n-k+1)*previous
        assert term % (k+1) == 0
        previous, numerator = numerator, term//(k+1)
        choose_n = choose_n*(n-k)//(k+1)
    if m == 1:
        assert best == F(1, 2)
    elif m % 2:
        assert best == F(m-1, n-1)
    else:
        assert best == 0
    return best


def subsets(size, take):
    for indices in combinations(range(size), take):
        yield sum(1 << j for j in indices)


def panel(x, y):
    """Each bit in a cell's signature represents one pair of chosen axes."""
    full = [0]*(x*y)
    last = [0]*(x*y)
    second = [0]*(x*y)
    draws = 0
    for rows in subsets(x, x-x//2):
        for cols in subsets(y, y//2):
            for cell in range(x*y):
                i, j = divmod(cell, y)
                if rows >> i & 1:
                    full[cell] |= 1 << draws
                elif cols >> j & 1:
                    second[cell] |= 1 << draws
                else:
                    last[cell] |= 1 << draws
            draws += 1
    return full, second, last, draws


def mask_tests():
    for m in range(1, 8):
        half_characters(m)
    for x, y in ((4, 4), (3, 6)):
        _, _, last, draws = panel(x, y)
        signature, least = 0, draws
        for k in range(1, 1 << (x*y)):
            # The reflected Gray code toggles its lowest set bit on step k.
            signature ^= last[(k & -k).bit_length()-1]
            least = min(least, signature.bit_count())
        expected = 0 if x == 4 else F(1, 3)*F(2, 5)
        assert F(least, draws) == expected
        print("Matrix size, supports, minimum last", x, y, (1 << (x*y))-1, F(least, draws))

    n = 6
    first, second, last, draws = panel(n, n)
    for k in (1, 2, 3, 4, 36):
        least = 2*draws
        for support in combinations(range(n*n), k):
            hits = 0
            for flip in (False, True):
                a = b = c = 0
                for cell in support:
                    if flip:
                        cell = cell % n*n+cell//n
                    a ^= first[cell]
                    b ^= second[cell]
                    c ^= last[cell]
                assert (a ^ b ^ c) == ((1 << draws)-1)*(k % 2)
                assert c.bit_count()*25 >= 4*draws
                hits += (a | b | c).bit_count()
            if k == 2:
                i, j = support
                shared = i//n == j//n or i % n == j % n
                if shared:
                    assert hits*20 == 2*draws*9
                else:
                    assert hits*5 >= 2*draws*3
            least = min(least, hits)
        assert least == 2*draws*{1: 1, 2: F(9, 20), 3: 1, 4: F(3, 10), 36: 1}[k]
        print("Six by six marks, supports, minimum recovery", k, comb(n*n, k), F(least, 2*draws))


def bits(x):
    return (x-1).bit_length()


def strip(u, v, b, a, flipped):
    if a == u:
        parts = [(0, 0, u, b), (0, b, u, v-b)]
    else:
        parts = [(0, 0, a, b), (a, 0, u-a, b), (0, b, u, v-b)]
    if flipped:
        return [(j, i, w, h) for i, j, h, w in parts]
    return parts


def search(tables):
    @cache
    def plan(x, y, d, extra):
        """Return rectangles and child allowances, or None on exact infeasibility."""
        area = x*y
        if extra < 0 or y > tables[d][x]:
            return None
        if area == 1:
            return ()
        if bits(x)+bits(y) <= d:
            if y > 1:
                parts = strip(x, y, y//2, x, False)
            else:
                parts = strip(y, x, x//2, y, True)
            return tuple((part, 0) for part in parts)
        if extra == 0:
            return None
        if area+extra >= 1 << d:
            parts = pieces(tables, x, y, d)
            return tuple((part, (1 << (d-min(i, len(parts)-1)))-part[2]*part[3])
                         for i, part in enumerate(parts, 1))

        for flipped in (False, True):
            u, v = (y, x) if flipped else (x, y)
            first, later = tables[d-1], tables[d-2]
            low = max(1, v-first[u], (area-extra+2*u-1)//(2*u))
            for r in range(low, min(v-1, first[u])+1):
                left = extra+u*(2*r-v)
                if plan(u, r, d-1, extra) is None or plan(u, v-r, d-1, left) is None:
                    continue
                parts = strip(u, v, v-r, u, flipped)
                return tuple(zip(parts, (left, extra)))
            # A feasible three-part cut needs 4*u*b <= 3*(area+extra).
            high = min(v-1, 3*(area+extra)//(4*u))
            for b in range(max(1, v-later[u]), high+1):
                start = max(1, u-later[b], u-(u*(v-b)+extra)//b)
                stop = min(u-1, first[b], (area+extra)//(2*b))
                if start > stop or plan(u, v-b, d-2, extra) is None:
                    continue
                for a in range(start, stop+1):
                    middle = extra+u*(v-b)-(u-a)*b
                    left = extra+area-2*a*b
                    if plan(u-a, b, d-2, middle) is None or plan(a, b, d-1, left) is None:
                        continue
                    parts = strip(u, v, b, a, flipped)
                    return tuple(zip(parts, (left, middle, extra)))
        return None
    return plan


@cache
def brute(x, y, d):
    """Unpruned minimax recurrence in total visits, for tiny instances."""
    if x*y == 1:
        return 0
    if d < 1:
        return inf
    best = inf
    for u, v in ((x, y), (y, x)):
        for b in range(1, v):
            binary = u*b+max(brute(u, b, d-1), brute(u, v-b, d-1))
            best = min(best, binary)
            if d >= 2:
                for a in range(1, u):
                    visits = max(a*b+brute(a, b, d-1), u*b+brute(u-a, b, d-2),
                                 u*b+brute(u, v-b, d-2))
                    best = min(best, visits)
    return best


def walk_tree(plan):
    @cache
    def walk(x, y, d, extra, width):
        """Count leaves and worst singleton paths, optionally padding right columns."""
        if width == 0:
            return 0, 0, 0
        if x*y == 1:
            return 1, 0, 0
        cut = plan(x, y, d, extra)
        assert cut and len(cut) in (2, 3)
        for ((i, j, h, w), _), ((r, c, u, v), _) in combinations(cut, 2):
            assert i+h <= r or r+u <= i or j+w <= c or c+v <= j
        visits = calls = total = worst = longest = 0
        for idx, ((i, j, h, w), allowance) in enumerate(cut):
            assert 0 <= i < i+h <= x and 0 <= j < j+w <= y
            active = max(0, min(w, width-j))
            cost = min(idx+1, len(cut)-1)
            if idx < len(cut)-1 and active:
                visits += h*active
                calls += 1
            leaves, child, depth = walk(h, w, d-cost, allowance, active)
            total += leaves
            if leaves:
                worst = max(worst, visits+child)
                longest = max(longest, calls+depth)
        assert total == x*width and longest <= d and worst <= x*y-1+extra
        return total, worst, longest
    return walk


def singletons(plan, x, y, d, extra):
    worst = 0
    for row in range(x):
        for col in range(y):
            h, w, remaining, budget = x, y, d, extra
            visits = 0
            i, j = row, col
            while h*w > 1:
                cut = plan(h, w, remaining, budget)
                for idx, ((top, left, h, w), budget) in enumerate(cut):
                    if idx < len(cut)-1:
                        visits += h*w
                        remaining -= 1
                    if top <= i < top+h and left <= j < left+w:
                        i -= top
                        j -= left
                        break
                else:
                    raise AssertionError("lost singleton")
            assert remaining >= 0 and i == j == 0
            worst = max(worst, visits)
    return worst


def visits():
    plan = search(capacity(SIDE, 23))
    walk = walk_tree(plan)
    checked = paths = 0
    for x in range(1, 9):
        for y in range(1, 9):
            for d in range(7):
                optimum = brute(x, y, d)
                checked += 1
                if optimum == inf:
                    assert plan(x, y, d, 1 << d) is None
                    continue
                e = optimum-x*y+1
                assert e >= 0 and plan(x, y, d, e-1) is None
                assert walk(x, y, d, e, y)[1] == optimum == singletons(plan, x, y, d, e)
                paths += x*y
    print("Small optimum checks, singleton paths", checked, paths)
    # On an all-even path with no repeat, every non-final query can isolate
    # at most one singleton since the positive branch cannot split that set.
    for query in range(1, 256):
        singleton_replies = {tuple(bool((1 << i) & followup) for followup in range(256)
                                    if not followup & query)
                             for i in range(8) if query >> i & 1}
        assert len(singleton_replies) == 1
    assert TOTAL-1 > 23

    lo, hi = 0, 1024
    assert plan(HALF, HALF, 21, lo) is None and plan(HALF, HALF, 21, hi)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if plan(HALF, HALF, 21, mid) is None:
            lo = mid
        else:
            hi = mid
    print("Infeasible, feasible, states, first cut", lo, hi, plan.cache_info().currsize,
          plan(HALF, HALF, 21, hi))
    assert hi == 655
    for depth, extra in ((21, hi), (22, 0)):
        count, cost, length = walk(HALF, HALF, depth, extra, HALF)
        padded = walk(HALF, HALF, depth, extra, HALF-1)
        assert count == HALF**2 and cost == count-1+extra
        assert padded[0] == count-HALF and padded[1] <= cost
        for lost in (0, HALF):
            # First arm consists of two squares. Query its left square first.
            root = 2*count-lost
            right = padded if lost else (count, cost, length)
            lengths = (length+2, right[2]+2, length+2, length+2)
            charges = (root+count+cost, root+count+right[1], root+count+cost, root+count+cost)
            assert max(charges) == TOTAL-lost-1+extra
            assert max(lengths) == depth+2
            print("Omitted, leaves, visits, calls", lost, TOTAL-lost, max(charges), max(lengths))
    blocks = [(871, 1097), (512, 871), (871, 286), (512, 512)]
    paid = 0
    charges = []
    for i, (w, h) in enumerate(blocks, 1):
        if i < len(blocks):
            paid += w*h
        depth = 21-min(i, 3)
        extra = HALF**2-paid-w*h
        size, cost, length = walk(h, w, depth, extra, w)
        assert size == w*h and length <= depth
        charges.append(paid+cost)
    assert sum(w*h for w, h in blocks) == HALF**2
    assert max(charges) == HALF**2-1
    print("Interleaved branch visits", charges)


def pair_separation():
    # On the last 512 square, bisect width down to one first, then height.
    blocks = [(HALF, SIDE), (HALF, HALF), (871, 1097), (512, 871), (871, 286)]
    blocks += [(1 << k, 512) for k in reversed(range(9))]
    blocks += [(1, 1 << k) for k in reversed(range(9))]
    blocks.append((1, 1))
    assert len(blocks) == 24 and sum(x*y for x, y in blocks) == TOTAL
    matched = []
    for swap in (False, True):
        same = sum(x*y*((y if swap else x)-1) for x, y in blocks)
        matched.append(1-F(same, TOTAL*(SIDE-1)))
    separated = 1-F(sum(x*y*(x-1)*(y-1) for x, y in blocks), TOTAL*(SIDE-1)**2)
    print("Ordered pairs, common axis and distinct axes", *matched, separated)
    return min(sum(matched)/2, separated)


def scores():
    c = half_characters(HALF)**2
    split = F(HALF, SIDE-1)
    a = 3*split/4
    all_pairs = pair_separation()
    assert all_pairs > a
    cap, unit = F(CAP), F(UNIT)
    tail = cap**3/(1-4*unit)/24
    sampling = F(SIDE*(SIDE+1)-2, 1 << 128)
    debit = F(RISK)+sampling+SURVIVORS*F("1.919270195e-11")
    omission = cap*HALF/TOTAL
    print("Arbitrary, pair, omitted charge", *map(float, (c, a, omission)))
    for rho in (F(1), F(".99")):
        t = SURVIVORS*F("1.781072417990197")*32*rho/333192839
        gross = 1-upper_exp(t)-2*unit
        odd = (1-upper_exp(2*t))/2-2*cap**2*unit/(1-2*unit)
        simple = odd+c*(gross-odd)-debit
        sharp = odd+a*(gross-odd)-(a-c)*tail-debit
        full = odd+all_pairs*(gross-odd)-(all_pairs-c)*tail-debit
        assert full > sharp > sharp-omission > simple > simple-omission > F(TARGET)
        print("Density, simple, trimmed, transpose, trimmed, full path", *map(
            float, (rho, simple, simple-omission, sharp, sharp-omission, full)))
    for fee in fees():
        balance = YEAR-F(fee)
        print("Seconds fixed, per call, per visit, per interleaved visit", *map(
            float, (fee, balance/23, balance/(TOTAL-1+655), balance/(TOTAL-1))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    mask_tests()
    visits()
    scores()
