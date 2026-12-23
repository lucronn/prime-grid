"""Exact row strips, signed interval trees and mixed shifts of the full inverse."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import factorial, isqrt, log2

from pell import floor_sum
from prime_norm_half_curve import order
from prime_norm_half_jump import positive
from prime_norm_half_lottery_pull import first, second
from prime_norm_half_lottery_relabel import unaries
from prime_norm_prefix import H


def invert(target, size):
    """Solve g(t) = target modulo a power of two, doubling precision."""
    root, modulus = target % 2, 2
    while modulus < size:
        modulus = min(size, modulus**2)
        root += (target-second(root))*pow(16*root+3, -1, modulus)
        root %= modulus
    assert (second(root)-target) % size == 0
    return root


def strip_indices(start, step, modulus, width, rows, stats):
    """Return all row indices with low residue in [0, width)."""
    assert 0 < width < modulus

    def count(n):
        stats["floor sums"] += 2
        return (floor_sum(n, modulus, step, start)
                - floor_sum(n, modulus, step, start-width))

    def descend(left, right, before, after):
        stats["strips visited"] += 1
        if before == after:
            stats["rejected strips"] += 1
        elif right == left+1:
            yield left
        else:
            mid = (left+right)//2
            earlier = count(mid)
            yield from descend(left, mid, before, earlier)
            yield from descend(mid, right, earlier, after)

    yield from descend(0, rows, 0, count(rows))


def signed_product(left, right, origin, step, rows, size):
    """Join actual integer degrees, including all possible extra turns."""
    table = defaultdict(list)
    for value, t in right:
        table[value].append(t)
    high = max(table)
    hits = []
    for value, v, branch in left:
        for r in range(rows):
            gap = origin+r*step-value
            for i in range(-(gap//size), (high-gap)//size+1):
                for t in table[gap+i*size]:
                    hits.append((v, branch, t, r, i))
    return sorted(hits)


def row_grid(base, size, origin, step, rows, clip, stats):
    left, right = unaries(clip)
    low = min(t for _, t in right)
    width = len(right)
    assert low+width-1 == max(t for _, t in right)
    strip = 16*base**2
    assert size % strip == 0 and 128*base**3 % size == 0
    assert step % (2*base) == base and (rows-1)*(width-1) < strip
    direct = signed_product(left, right, origin, step, rows, size)
    full, filtered = [], []
    for value, v, branch in left:
        stats["first inputs"] += 1
        t0 = invert(origin-value, size)
        unit = pow(16*t0+3, -1, size)
        linear = step*unit % size
        square = -8*step**2*unit**3 % size
        slope = (linear+square) % strip
        selected = list(strip_indices(t0-low, slope, strip, width, rows, stats))
        count = 0
        for r in range(rows):
            actual = invert(origin+r*step-value, size)
            root = (t0+r*linear+r*r*square) % size
            assert root == actual
            assert (root-t0-slope*r) % strip == 0
            stats["row values"] += 1
            t = low+(root-low) % size
            exact = t < low+width
            stats["omitted lower"] += t == low
            affine = low+(t0-low+r*slope) % strip
            assert (r in selected) == (affine < low+width)
            stats["tangent misses"] += (r in selected) != ((t0-low+r*linear) % strip < width)
            stats["linear misses"] += exact != ((t0-low+r*linear) % size < width)
            if exact:
                count += 1
                turn = (value+second(t)-origin-step*r)//size
                full.append((v, branch, t, r, turn))
            if r in selected:
                gap, remainder = divmod(value+second(affine)-origin-step*r, size)
                if not remainder:
                    filtered.append((v, branch, affine, r, gap))
        assert count <= 2
        stats["affine survivors"] += len(selected)
        stats["repeated affine"] += len(selected) >= 2
        stats["empty first"] += not selected
    assert sorted(full) == sorted(filtered) == direct
    stats["grids"] += 1
    stats["full hits"] += len(direct)
    stats["negative turns"] += sum(i < 0 for *_, i in direct)
    stats["positive turns"] += sum(i > 0 for *_, i in direct)
    stats["multiple representations"] += sum(n > 1 for n in Counter(
        (r, i) for _, _, _, r, i in direct).values())
    return direct


def packets():
    stats = Counter()
    for j, rows, odd, shift in product((3, 4, 5, 6), (2, 4), (1, 3, 5), (0, 7, 29)):
        base, size = 2**j, 2**(3*j+5)
        row_grid(base, size, size+shift, base*odd, rows, 3*size, stats)
    assert min(stats.values()) > 0
    print("ordinary packets", dict(stats))
    stats = Counter()
    size = 2**14
    start = 3*size//4
    counts = positive(96*size+31)
    for origin in range(start, start+75):
        guarded = (96*(origin+size)+31) % 25 == 5
        hits = row_grid(8, size, origin, 200, 4, size-1, stats)
        assert all(i in (0, 1) for *_, i in hits)
        counts_by_row = Counter(r for _, _, _, r, i in hits if i == 0)
        for r in range(4):
            assert counts_by_row[r] == counts[96*(origin+200*r)+31]
        if guarded:
            assert not any(i for *_, i in hits)
            stats["guarded"] += 1
        elif any(i for *_, i in hits):
            stats["unguarded errors"] += 1
    assert stats["guarded"] == 3 and stats["unguarded errors"]
    print("one-turn guard", dict(stats))


def multiplicities():
    stats = Counter()
    for modulus in (16, 32, 64):
        for width in (1, 4, 7, modulus//2):
            for gap in (1, 2, 3, 4, 6, 7):
                step = 1 << order(gap)
                actual = sum((x+gap*y) % modulus < width
                             for x in range(width) for y in range(1, modulus, 2))
                count = sum(((width-1-x-step)//(2*step)+1)
                            for x in range(width))
                count += sum((x+step)//(2*step) for x in range(width))
                assert actual == step*count
                assert abs(2*actual-width**2) <= 2*step*width
                stats["affine pairs"] += 1
    # Three hits are possible when the determinant no longer excludes them.
    for rows in (4, 8):
        for base in (2, 4, 8):
            for size in (16*base**2, 32*base**2, 64*base**2, 128*base**2):
                roots = [invert(r*base, size) for r in range(rows)]
                for a, b, c in combinations(range(rows), 3):
                    volume = (b-a)*(c-a)*(c-b)
                    det = (b-a)*(roots[c]-roots[a])-(c-a)*(roots[b]-roots[a])
                    expected = 8*base**2*volume
                    if det:
                        assert min(order(det), order(size)) == min(order(expected), order(size))
                    else:
                        assert expected % size == 0
                    if not det:
                        stats["collinear triples"] += 1
                    stats["determinants"] += 1
    assert stats["collinear triples"]
    print("multiplicities", dict(stats))


def tree_cost(groups, top_first):
    """Oracle membership from exact extrema. Count every visited node."""
    if min(groups) == max(groups):
        return 1, 1, int(groups[0] != 0)
    half = len(groups)//2
    left, right = (groups[:half], groups[half:]) if top_first else (groups[::2], groups[1::2])
    a, b, c = tree_cost(left, top_first)
    x, y, z = tree_cost(right, top_first)
    return 1+a+x, b+y, c+z


def adaptive(groups):
    """Minimum leaves with any adaptive choice of the next free bit."""
    bits = len(groups).bit_length()-1
    masks = [sum(1 << i for i in range(len(groups)) if i & (1 << j)) for j in range(bits)]
    colors = [sum(1 << i for i, value in enumerate(groups) if value == sign)
              for sign in (-1, 0, 1)]

    @cache
    def solve(active):
        if any(active & color == active for color in colors):
            return 1
        return min(solve(active & mask)+solve(active & ~mask) for mask in masks
                   if active & mask and active & ~mask)

    ans = solve((1 << len(groups))-1)
    solve.cache_clear()
    return ans


def trees():
    for bits in (4, 6, 8, 10, 12, 14):
        n = 2**bits
        size = 8*n*n
        low = (-3-isqrt(9+32*size)+15)//16
        high = (-3+isqrt(9+32*size))//16
        assert second(low-1) > size >= second(low)
        assert second(high+1) > size >= second(high)
        stats = Counter()
        for branch, origin in product((0, 1), (0, 1, n*n//2+7)):
            roots = [invert(origin-first(v, branch), size) for v in range(n)]
            signed = [(t+size//2) % size-size//2 for t in roots]
            groups = [int(t > high)-int(t < low) for t in signed]
            shifted = [int((t-low) % size > high-low) for t in roots]
            assert shifted == [abs(g) for g in groups]
            assert len(set(t % n for t in roots)) == n
            changes = sum((a > 0) != (b > 0) for a, b in zip(groups, groups[1:]))
            edges = [sum((groups[i] > 0) != (groups[i ^ (1 << bit)] > 0) for i in range(n))
                     for bit in range(bits)]
            stats["inputs"] += n
            stats["hits"] += groups.count(0)
            stats["changes"] += changes
            stats["bit flips"] += sum(edges)
            for data, label in ((groups, "signed"), (shifted, "translated")):
                costs = []
                for top_first in (True, False):
                    visits, leaves, misses = tree_cost(data, top_first)
                    assert visits == 2*leaves-1
                    code = label+(" high" if top_first else " low")
                    costs.append(leaves)
                    stats[code+" visits"] += visits
                    stats[code+" rejected"] += misses
                if label == "signed":
                    assert costs[0] >= changes+1
                    assert costs[0] >= edges[0] and costs[1] >= edges[-1]
                if bits <= 8:
                    optimum = adaptive(data)
                    assert optimum <= min(costs)
                    if label == "signed":
                        assert n*log2(optimum)+1e-8 >= sum(edges)
                    stats[label+" adaptive visits"] += 2*optimum-1
        ordered = [-1]*(n//2)+[1]*(n//2)
        assert tree_cost(ordered, True) == (3, 2, 2)
        print("bits", bits, dict(stats))


def taylor(v, branch, origin, modulus, degree):
    """Use the inverse recurrence, independent of the square-root series."""
    t = invert(origin-first(v, branch), modulus)
    reciprocal = pow(16*t+3, -1, modulus)
    coeff = [t]
    for j in range(1, degree+1):
        source = {1: 12*v+6*branch-1, 2: 6}.get(j, 0)
        source += 8*sum(coeff[k]*coeff[j-k] for k in range(1, j))
        coeff.append(-source*reciprocal % modulus)
        assert order(coeff[j]) == 2*j-4+j.bit_count()+j % 2
    return coeff


def differences(values, jumps):
    if not jumps:
        return values[0]
    half = len(values)//2
    return differences([x-y for x, y in zip(values[half:], values[:half])], jumps[1:])


def phases():
    stats = Counter()
    modulus = 2**192
    for v, origin, branch in product((-7, 0, 5), (0, 1, 17, 73), (0, 1)):
        coeff = taylor(v, branch, origin, modulus, 12)
        for shift in (1, 3, -5, 2, 16, 2**15, 2**31):
            alt = taylor(v+shift, branch, origin, modulus, 12)
            t = order(shift)
            assert order(alt[3]-coeff[3]) == t+7
            assert order(alt[4]-coeff[4]) == t+9
            stats["shifted jets"] += 1
            for a, b in ((1, 0), (0, 1), (1, -1), (2, -2), (1, 3), (2**(t+2)-1, 1)):
                first_order = order(a+b) if a+b else 256
                second_order = t+order(b) if b else 256
                scale = min(first_order, second_order)
                degree = 4 if first_order == second_order+2 else 3
                leading = a*coeff[degree]+b*alt[degree]
                assert order(leading) == min(first_order+5, second_order+7)
                assert all((a*x+b*y) % 2**scale == 0 for x, y in zip(coeff[1:], alt[1:]))
                if degree == 4:
                    assert (a*coeff[3]+b*alt[3]) % 2**(scale+8) == 0
                    stats["cubic cancellations"] += 1
                precision = 160-scale
                jump_bits = precision//degree
                loss = order(leading)-scale+order(factorial(degree))
                assert loss <= 10
                jumps = [2**jump_bits*(2*j+1) for j in range(degree-1)]
                last = precision-loss-sum(map(order, jumps))-1
                assert min(last, jump_bits) > loss
                jumps.append(2**last)
                values = []
                for mask in range(2**degree):
                    z = sum(u for j, u in enumerate(jumps) if mask >> j & 1)
                    left = invert(origin-first(v+z, branch), modulus)
                    right = invert(origin-first(v+shift+z, branch), modulus)
                    actual = a*left+b*right
                    polynomial = sum((a*x+b*y)*z**j for j, (x, y) in enumerate(zip(coeff, alt)))
                    assert (actual-polynomial) % 2**160 == 0
                    values.append(actual)
                assert differences(values, jumps) % 2**160 == 2**159
                stats["phase flips"] += 1
    assert stats["cubic cancellations"]
    print("two-point tests", dict(stats))


def physical():
    k, m, b = H//2, H-59, 110_730_997
    s = k-24
    assert 6*2**11+1 < 401408
    assert 3*b >= m > 2*b+3+3*9
    assert k+10 < 2*b+4
    p = b+2
    assert 110_730_947 <= p <= 111_019_983
    main = 2*s-2*p
    assert main-(p-p/128+100) > 864_750
    assert 3*s-4*b-9 == 55_365_191
    for d in (3, 4):
        lower = m-k-524288
        smallest = lower//d-10-(d-1)*10_000_000
        largest = m//d+d-1
        assert smallest > 11_390_000 and largest <= 110_730_930
        assert s-largest-10_000_000-3 > 10_000_000
        assert (2*524288+4)+30+131056 < 1_249_998
    assert 320*10**9*8*365*86400 < 2**67
    print("physical s, half, low main exponent, repeat exponent", s, s//2, main, 3*s-4*b-9)


if __name__ == "__main__":
    physical()
    phases()
    multiplicities()
    packets()
    trees()

