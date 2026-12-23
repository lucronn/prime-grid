"""Probability and geometry checks for odd first probes with no prior history."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

from gfn_theta_balanced import bits, search, walk_tree
from gfn_theta_compact_mass import TMAX, U
from gfn_theta_compact_tree import capacity
from gfn_theta_rectangle_arms import RISK, SIDE, SURVIVORS, TARGET, YEAR, fees
from gfn_theta_rectangle_arms_audit import upper_exp


@cache
def minimum(n, s):
    """Every support size, using integer coefficients of the signed weight enumerator."""
    previous, current = 0, 1
    choose = 1
    best = small = F(1)
    expected = F(n-s, n)
    for j in range(n+1):
        if n <= 10:
            exact = sum((-1)**len(set(mask) & set(range(j)))
                        for mask in combinations(range(n), s))
            assert exact*choose == current*comb(n, s)
        if j:
            chance = F(choose-current, 2*choose)
            if chance < best:
                best, position = chance, j
            if j <= 4:
                small = min(small, chance)
        numerator = (n-2*s)*current-(n-j+1)*previous
        assert numerator % (j+1) == 0
        previous, current = current, numerator//(j+1)
        choose = choose*(n-j)//(j+1)
    if n > 10:
        assert best == expected and position == n-1
        assert small == F(2*s*(n-s), n*(n-1))
    return best, small


def first_controls():
    for n in range(2, 11):
        for s in range(1, n):
            minimum(n, s)
    n, s = 4, 3
    for axis in (0, 1):
        # Exclude coordinate 3 of this axis, keeping 12 variable cells.
        cells = [p for p in product(range(n), repeat=2) if p[axis] != n-1]
        queries = []
        for rows, cols in product(combinations(range(n), s), repeat=2):
            if n-1 not in (rows, cols)[axis]:
                queries.append(sum(1 << i for i, (x, y) in enumerate(cells)
                                   if x in rows and y in cols))
        floor = min(sum((mask & value).bit_count() % 2 for mask in queries)
                    for value in range(1, 1 << len(cells)))
        # Selecting every row can erase a row pair with identical columns.
        assert floor == 0
    assert minimum(4, 2)[0] == 0
    for axis in (0, 1):
        # Exhaust a four-by-four change block with the deleted index outside it.
        masks = [0]*16
        count = 0
        for rows, cols in product(combinations(range(6), 3), repeat=2):
            if 5 in (rows, cols)[axis]:
                continue
            for j in range(16):
                if j//4 in rows and j % 4 in cols:
                    masks[j] |= 1 << count
            count += 1
        signature = 0
        best = count
        for k in range(1, 1 << 16):
            signature ^= masks[(k & -k).bit_length()-1]
            best = min(best, signature.bit_count())
        assert F(best, count) == minimum(5, 3)[0]*minimum(6, 3)[0]
        assert masks[0] and masks[0].bit_count() < count
    print("Restricted support controls", 2*(4095+65535), "minimum on 6 axes", F(best, count))


def rate(n, take):
    return F(2*take*(n-take), n*(n-1))


def pair_bounds(n, a, b, c):
    column = F(a*rate(n, b)+(n-a)*rate(n, c), n)
    row = rate(n, a)
    distinct = (row+F(a*(a-1), n*(n-1))*rate(n, b)
                +F((n-a)*(n-a-1), n*(n-1))*rate(n, c))
    return row, column, distinct


def small_pairs():
    n = 6
    for a, b, c in ((3, 5, 4), (5, 3, 3), (3, 3, 0)):
        # b and c refer to nested row prefixes. No permutation is needed
        # when placements are averaged over all ordered distinct pairs.
        labels = {}
        for x, y in product(range(n), repeat=2):
            labels[x, y] = (x < a, y < (b if x < a else c))
        totals = [0]*3
        hits = [0]*3
        for first, second in combinations(labels, 2):
            axis = 0 if first[1] == second[1] else 1 if first[0] == second[0] else 2
            totals[axis] += 1
            hits[axis] += labels[first] != labels[second]
        row, col, distinct = [F(h, t) for h, t in zip(hits, totals)]
        assert (row, col, distinct) == pair_bounds(n, a, b, c)
        assert min(row, col) <= (row+col)/2
        print("Tiny separation", a, b, c, row, col, distinct)


def interleave(tables):
    n = SIDE
    blocks = ((1743, 2193), (1023, 1742), (1743, 573), (1023, 1024))
    assert sum(x*y for x, y in blocks) == n*n
    walk = walk_tree(search(tables))
    paid = 0
    for i, (x, y) in enumerate(blocks, 1):
        depth = 23-min(3, i)
        if i != 4:
            paid += x*y
        # Ordinary halving for a binary-padded block, otherwise use a
        # bounded number of smaller-half cuts down to a compact subproblem.
        dx, dy = (0, 0) if bits(x)+bits(y) <= depth else (1, 7 if i == 1 else 6)
        @cache
        def check(w, h, d, rows, cols):
            if not rows and not cols:
                extra = 0 if bits(w)+bits(h) <= d else (1 << d)-w*h
                return walk(w, h, d, extra, h)
            if cols:
                cut = w//2
                left = check(cut, h, d-1, rows, cols-1)
                right = check(w-cut, h, d-1, rows, cols-1)
                cost = cut*h
            else:
                cut = h//2
                left = check(w, cut, d-1, rows-1, cols)
                right = check(w, h-cut, d-1, rows-1, cols)
                cost = w*cut
            return left[0]+right[0], cost+max(left[1], right[1]), 1+max(left[2], right[2])
        leaves, visits, length = check(x, y, depth, dy, dx)
        assert leaves == x*y and length <= depth and paid+visits <= n*n-1
        print("Branch, height, width, depth, branch visits", i, y, x, length, paid+visits)
    assert paid+visits == n*n-1


def price(a, b, c):
    n = SIDE
    x, small_x = minimum(n, a)
    y, small_y = minimum(n, b)
    reduced_x = minimum(n-1, a)[0]
    reduced_y = minimum(n-1, b)[0]
    first_x = F(n-a, n)*reduced_x*y
    first_y = F(n-b, n)*reduced_y*x
    averaged = (first_x+first_y)/2
    assert averaged > F(".017")
    print("First sizes, unrestricted, exclude column, exclude row, average",
          a, b, *map(float, (x*y, first_x, first_y, averaged)))
    row, column, distinct = pair_bounds(n, a, b, c)
    pair = min((row+column)/2, distinct)
    four = small_x*small_y
    assert pair > four
    print("Same row, same column, pair, four", *map(float, (row, column, pair, four)))
    third = TMAX**3/(1-4*U)
    sampling = F(n*(n+1)-2, 1 << 128)
    debit = F(RISK)+SURVIVORS*F("1.919270195e-11")+sampling
    for rho in (F(1), F(".99")):
        t = SURVIVORS*F("1.781072417990197")*32*rho/333192839
        hit = 1-upper_exp(t)-2*U
        odd = (1-upper_exp(2*t))/2-2*TMAX**2*U/(1-2*U)
        net = odd+pair*(hit-odd)-(pair-four)*third/24-four*third/120-debit
        assert net > F(TARGET)
        print("Density, net", float(rho), float(net))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    first_controls()
    small_pairs()
    tables = capacity(SIDE, 23)
    for a in (2047, 1867):
        # First 2047 by a, second 2047 by (2766-a), last 719 by 2766.
        # Hold the split into 2047 and 719 columns fixed and vary the first height.
        assert tables[22][2047] >= a and tables[21][2047] >= SIDE-a
        assert tables[21][SIDE] >= 719
        price(2047, a, 0)
    interleave(tables)
    price(1743, 2193, 1742)
    price(2069, 1847, 0)
    print("Slow seconds per visit with and without interleaving",
          *[float((YEAR-max(fees()))/amount) for amount in (SIDE**2-1, 2**23-1)])
