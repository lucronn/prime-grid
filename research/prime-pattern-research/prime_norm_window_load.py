"""Raw physical loads of folded conic sections and exact offset comparisons."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import isqrt, log2, pi, sqrt

from prime_norm_window_strips import R, b, f
from prime_norm_window_zero import pascal, submasks, xor_sum

K_BITS = 110730963


def dyadic(a, d, width):
    return a*pow(d, -1, width) % width


def residue_histogram(width):
    squares = [0]*width
    for w in range(width):
        squares[5*w*w % width] += 1
    assert sum(x*x for x in squares) <= (width.bit_length()+1)*width
    return squares


def upper_counts(squares, kappa):
    counts = squares[-kappa:]+squares[:-kappa]
    step = 1
    while step < len(counts):
        for start in range(0, len(counts), step*2):
            for i in range(start, start+step):
                counts[i] += counts[i+step]
        step *= 2
    return counts


def totals():
    stats = Counter()
    levels = {}
    for depth in range(1, 11):
        width = 1 << depth
        squares = residue_histogram(width)
        nonzero = [(s, c) for s, c in enumerate(squares) if c]
        pop = [i.bit_count() for i in range(width)]
        powers = [3**k for k in pop]
        results = []
        for kappa in range(width):
            counts = upper_counts(squares, kappa)
            peak = max(v << k for v, k in zip(counts, pop))
            raw = sum(v << k for v, k in zip(counts, pop))
            distinct = sum(counts)
            assert raw == sum(c*powers[(s+kappa) % width] for s, c in nonzero)
            assert distinct == sum(c << pop[(s+kappa) % width] for s, c in nonzero)
            if depth >= 3:
                tail = levels[depth-2][kappa//4]
                for column, z in ((1, 3), (2, 2)):
                    odd_term = 4*z**pop[(kappa+5) % 8]*(1+z)**(depth-3)
                    even_term = 2*z**pop[kappa % 4]*tail[column]
                    assert (raw if z == 3 else distinct) == odd_term+even_term
                    stats["recursions"] += 1
            results.append((peak, raw, distinct))
            stats["rates"] += width
            if depth <= 6:
                for mask in range(width):
                    js = list(submasks(mask))
                    for z, floor in ((2, Q(80, 207)), (3, Q(23, 116))):
                        cost = sum(counts[j]*(z-1)**pop[j] for j in js)
                        assert cost == sum(c*z**pop[mask & ((s+kappa) % width)]
                                           for s, c in nonzero)
                        assert cost >= width*floor*Q(z+1, 2)**pop[mask]
                        stats["partial"] += 1
        levels[depth] = results
        best = dyadic(-4, 3, width)
        assert results[best][0] == min(x[0] for x in results) == width
        if depth >= 2:
            assert results[best][1] == min(x[1] for x in results)
            assert sum(x[1] == results[best][1] for x in results) == 1
        if depth % 4 == 3:
            unique = dyadic(-4, 5, width)
            assert results[unique][2] == min(x[2] for x in results)
            assert Q(results[unique][2], 3**depth) == Q(16, 39)+(
                Q(14, 27)-Q(16, 39))*Q(16, 81)**(depth//4)
        if depth >= 3 and depth % 2:
            assert Q(results[best][1], width**2) == Q(9, 40)+Q(7, 80)*Q(3, 8)**((depth-3)//2)
        assert results[-1][0] >= width*(1 << (depth//2))
        if depth == 10:
            for kappa in (best, dyadic(-4, 5, width), dyadic(-4, 15, width), 0, width-1):
                print("offset", kappa, results[kappa])
    print("totals", dict(stats))


def certificates():
    for z, numerators, denom in ((2, (80, 84, 102, 102), 207),
                                  (3, (23, 26, 34, 34), 116)):
        constants = [Q(t, denom) for t in numerators]
        h = Q(z+1, 2)
        equality = defaultdict(list)
        for kappa in range(8):
            for mask in range(8):
                state = 2*(kappa % 2)+mask % 2
                child = 2*(kappa//4)+mask//4
                odd = z**(((kappa+5) % 8) & mask).bit_count()/(2*h**mask.bit_count())
                even = z**(kappa & mask & 3).bit_count()/(2*h**(mask & 3).bit_count())
                diff = odd+even*constants[child]-constants[state]
                assert diff >= 0
                if not diff:
                    equality[state].append((kappa, mask))
        assert [equality[i] for i in range(4)] == [[(4, 6)], [(4, 7)], [(3, 6)], [(3, 5)]]
        print("certificate", z, constants, dict(equality))


def positions(period, width, n, odd, target):
    """Return clipped monomials for a single guarded band."""
    clip = isqrt(period)
    xvalues = [(x, f(x)) for x in range(-clip, clip+1) if f(x) < period]
    vvalues = [(v, b(v)) for v in range(-clip, clip+1) if b(v) < period]
    step = width*odd
    assert step < target < period-(n-1)*step
    inverse = pow(odd, -1, period)
    pairs = []
    wraps = 0
    for x, left in xvalues:
        for v, right in vvalues:
            offset = left+right-target
            if -step < offset <= (n-1)*step and offset % odd == 0:
                pairs.append((x, v, left, right, offset))
            if -step < offset-period <= (n-1)*step and (offset-period) % odd == 0:
                wraps += 1
    return xvalues, vvalues, pairs, wraps, inverse


def clipped():
    stats = Counter()
    for width in (4, 8, 16):
        period, odd, n = 512*width, 75, 4
        target = period//2
        while (72*(target+period)+17) % 25 != 5:
            target += 1
        pascals = list(pascal(period))
        order = period-1-(n-1)*width
        step = width*odd
        for band in range(4):
            t = target+25*band
            xs, vs, pairs, wraps, inv = positions(period, width, n, odd, t)
            assert not wraps
            stats["wrong guard wraps"] += positions(period, width, n, odd, t+1)[3]
            stats["missing odd"] += sum(-step < u+v-t <= (n-1)*step and (u+v-t) % odd != 0
                                        for _, u in xs for _, v in vs)
            stats["endpoint"] += sum(u+v-t in (-step, (n-1)*step)
                                     for _, u in xs for _, v in vs)
            cells = defaultdict(list)
            for x, v, left, right, offset in pairs:
                delta = -offset//odd % width
                rank = (offset//odd+delta)//width
                assert 0 <= rank < n
                cells[delta, right % width].append((x, v, rank))
            for sites in cells.values():
                for x, v, i in sites:
                    for y, u, j in sites:
                        if (x, v) == (y, u):
                            continue
                        p, q = 4*x+1, 9*v-1
                        a, c = 4*y+1, 9*u-1
                        small = 1 << ((width.bit_length()-1)//2)
                        assert (p-a) % width == 0
                        assert (q-c) % small == 0 or (q+c) % small == 0
                        assert 9*(p-a)*(p+a)+8*(q-c)*(q+c) == 72*(i-j)*step
                        stats["collisions"] += 1
            for sigma in range(width):
                lrow = xor_sum(pascals[(-1+inv*(t-u)-sigma) % period] for _, u in xs)
                rrow = xor_sum(pascals[(sigma-inv*v) % period] for _, v in vs)
                direct = xor_sum(1 << (i % width) for i in range(order+1)
                                 if (lrow >> (order-i)) & (rrow >> i) & 1)
                physical = []
                for x, v, left, right, offset in pairs:
                    w = (sigma+inv*(left-t)) % width
                    s = (sigma-inv*right) % width
                    if w & ~s:
                        continue
                    delta = -offset//odd % width
                    assert s-w == delta
                    stats["wrong sign"] += (offset//odd) % width != delta
                    physical.append((w, s))
                words = [sum(w & ~j == j & ~s == 0 for w, s in physical) for j in range(width)]
                assert direct == sum((v % 2) << j for j, v in enumerate(words))
                stats["sections"] += width
                for mask in range(width):
                    for j in submasks(mask):
                        folded = sum(words[j+high] for high in submasks(width-1-mask)) % 2
                        listed = sum(not ((w ^ s) & ~mask) and not (w & mask & ~j) and not (j & ~s)
                                     for w, s in physical)
                        assert folded == listed % 2
                        stats["folds"] += 1
    assert all(stats[k] for k in ("wrong guard wraps", "missing odd", "wrong sign", "endpoint"))
    print("clipped", dict(stats))



def mean_controls():
    width, odd, words = 16, 5, 4096
    step = width*odd
    inverse = pow(odd, -1, width)
    target = 2*words*step+1
    assert (72*target+17) % odd
    outer = target+words*step
    scale = isqrt(72*outer+17)+1
    cells = Counter()
    for x in range(-isqrt(outer), isqrt(outer)+1):
        left = f(x)
        for v in range(-isqrt(outer)//3-1, isqrt(outer)//3+2):
            offset = left+b(v)-target
            if -step < offset <= (words-1)*step and offset % odd == 0:
                cells[(left-target)*inverse % width, -b(v)*inverse % width] += 1
    gamma = sum((f(x)+b(v)-target) % odd == 0 for x in range(odd) for v in range(odd))/odd
    main = pi*gamma/sqrt(18)
    tolerance = 16*gamma*scale/words
    stats = Counter()
    maximum = 0
    for sigma in range(width):
        svals = [(sigma-inverse*b(v)) % width for v in range(width)]
        for mask in range(width):
            lists = {}
            for j in submasks(mask):
                selected = set()
                for w0, s0 in cells:
                    w, s = (w0+sigma) % width, (s0+sigma) % width
                    if not ((w ^ s) & ~mask or w & mask & ~j or j & ~s):
                        selected.add((w0, s0))
                lists[j] = selected
                stats["loads"] += 1
            for j, first in lists.items():
                for i, other in lists.items():
                    observed = sum(cells[c] for c in first & other)/words
                    factor = (1 << (i & j).bit_count())*sum(not ((i | j) & ~s)
                                                            for s in svals)/width
                    assert abs(observed-main*factor) <= tolerance*factor
                    if factor:
                        maximum = max(maximum, abs(observed/(main*factor)-1))
                    stats["overlaps"] += 1
            union = sum(cells[c] for c in set.union(*lists.values()))/words
            factor = sum(1 << (s & mask).bit_count() for s in svals)/width
            assert abs(union-main*factor) <= tolerance*factor
            stats["unions"] += 1
    print("mean", dict(stats), sum(cells.values()), maximum)


def retained_layers():
    even = odd = Q(0)
    for layer in range(1, 257):
        branches = [[(3**((kappa+5) % 8).bit_count()*Q(1, 16) +
                      3**(kappa % 4).bit_count()*Q(1, 8)*(even if kappa < 4 else odd))
                     for kappa in range(parity, 8, 2)] for parity in (0, 1)]
        even, odd = map(min, branches)
        if layer <= 4:
            width = 1 << (2*layer+1)
            active = [w for w in range(width) if w % (1 << layer)]
            costs = [sum(3**((kappa+5*w*w) % width).bit_count() for w in active)
                     for kappa in range(width)]
            assert min(costs[::2]) == even*width**2
            assert min(costs[1::2]) == odd*width**2
    assert min(even, odd) > Q(9, 40)-Q(1, 2**300)
    upper = K_BITS-513
    assert .54*K_BITS-513 > .539*upper
    assert 2*.039**2*upper*log2(2.718) > 400000
    assert 49116220+.54*K_BITS < K_BITS-1800000
    print("retained", float(even), float(odd), K_BITS-49116220-.54*K_BITS)


def prices():
    # All inequalities on the physical exponents round toward larger costs.
    exponent = K_BITS*log2(1.5)
    log_positions = log2(24*4*32768)
    low = exponent+log_positions+log2(.9999847*16/39)
    assert low > 64000000
    # Crude anisotropic line and cross-group cell collision budgets.
    single_pair = 100+25+49116055
    exponent_pairs = log2(24)+34
    assert single_pair+exponent_pairs < 49116220
    assert 37_000_000+R+5-(221229713-49000000) < 49116000
    assert (2*R+3)/9+512*29 < 37_000_000
    assert log2(24*23)+34+log2(K_BITS+2)+2 < 80
    assert 2**27 > (R-55_365_481+1)*.7+1
    high = K_BITS-55_000_000
    assert high+17-.0002*high*log2(2.718)-(55_730_969-1) < -16000
    assert 55_730_969-2-.51*high > 27_308_170
    print("log prices", exponent, low, single_pair+exponent_pairs)
    for z, constant in ((2, 80/207), (3, 23/116)):
        slope = log2((z+1)/2)
        first = int((67-log_positions-log2(.9999847*constant))/slope)+1
        print("selected bits above 2^67 mean", z, first)


if __name__ == "__main__":
    totals()
    certificates()
    clipped()
    mean_controls()
    retained_layers()
    prices()
