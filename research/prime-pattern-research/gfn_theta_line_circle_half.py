"""Two binary coefficient replies on one presieved progression."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache, reduce
from itertools import combinations, product
from math import comb
from operator import xor

from gfn_theta_line_circle_cofactor import EXTRA, N, Y, decimal, up
from gfn_theta_line_circle_euler_read import convolve, unary
from gfn_theta_line_circle_project import MASS
from gfn_theta_line_linear import EXECUTION, FLOOR, rate


BITS = 23
SQUARE = D(".000291")
DENSITIES = (D(1), D(".99"))


def floor(mean, separation, cost, higher=False):
    p = decimal(separation)
    polynomial = mean+p*(mean**2/2+mean**3/4)
    if higher:
        assert p == D(".5")
        polynomial += mean**4/96+mean**5/384
    gates = D("1.2")**2/(Y-1)
    return ((-mean).exp()*polynomial - SQUARE - EXECUTION - gates -
            D(2)**-127 - D(2)**-128 - decimal(cost))


def profile(h):
    return [F(sum(comb(d, j)*comb(BITS-d, h-j) for j in range(1, h+1, 2)), comb(BITS, h))
            for d in range(1, BITS+1)]


def sparse(means):
    for h in range(1, BITS+1):
        probabilities = profile(h)
        choices = {F(".4"), F(".5"), *(x for x in probabilities if F(".4") <= x <= F(".5"))}
        best = None
        for r in choices:
            loss = sum(comb(BITS, k)*max(0, r-p) for k, p in enumerate(probabilities, 1))
            debit = up(N*EXTRA*loss/MASS**2)
            nominal, stressed = [floor(t, r, debit) for t in means]
            best = max(best or (), (stressed, nominal, r, debit, loss))
        stressed, nominal, r, debit, loss = best
        if h <= 5 or h == 12:
            print("Mask weight, separation, deficit, nominal, .99", h, r, float(debit),
                  round(nominal, 12), round(stressed, 12))
        if h <= 3:
            assert (stressed >= FLOOR) == (h == 3)
        if h == 3:
            assert loss == F(15619, 7) and r == F(76, 161)
            assert [i for i, p in enumerate(probabilities, 1) if p < r] == [1, 2, 3, 4, 5]
    for bits in (8, 9):
        # One fixed top coefficient, all other selected coefficients uniform.
        debit = up(F(N*(2**(BITS-bits)-1), 2)*EXTRA/MASS**2)
        scores = [floor(t, F(1, 2), debit) for t in means]
        print("Top bits, debit, nominal, .99", bits, float(debit), *(round(v, 12) for v in scores))
        assert (min(scores) > FLOOR) == (bits == 9)


def prices():
    assert N == 2**BITS
    means = [N*rate(25, rho) for rho in DENSITIES]
    assert all(D("1.1") <= t < D("1.2") for t in means)
    parallel = up(F(5, 16)*N*(N-1)*(N-2)*EXTRA/MASS**4)
    for higher in (False, True):
        debit = parallel if higher else F(0)
        scores = [floor(t, F(1, 2), debit, higher) for t in means]
        print("Through", 5 if higher else 3, "extra loss and floors", float(debit),
              *(round(v, 12) for v in scores))
        assert min(scores) > FLOOR
    sparse(means)
    atom = EXTRA/(MASS-EXTRA)/F(means[-1]-D("1e-40"))
    print("Atom, density cap", float(atom), float(atom*N))
    for bits in (16, 17, 23):
        r = (1-2*atom)*(F(1, 2)-N*atom/(4*bits))
        scores = [floor(t, r, F(0)) for t in means]
        print("Coordinates, separation, nominal, .99", bits, float(r),
              *(round(v, 12) for v in scores))
        assert (min(scores) > FLOOR) == (bits >= 17)
    for bits in (12, 13, 17, 23):
        c = decimal(1-atom*N/(2*bits))
        scores = []
        for t in means:
            single = t*(-t).exp()
            fair = t*(3*(-t/2).exp()+(-3*t/2).exp())/4
            scored = floor(t, F(0), F(".72")*atom)+c*(fair-single)
            scores.append(scored)
        print("All counts, coordinates, nominal, .99", bits, *(round(v, 12) for v in scores))
        assert (min(scores) > FLOOR) == (bits >= 13)
    for count in (13, 17, 23, 1771, N-1):
        size = (count-1).bit_length()
        assert F(2**size-count, 2**size)**128 < F(1, 2**128)


def chosen(i, mask):
    return (i & mask).bit_count() % 2


def decode(points, mask, side):
    pivot = mask & -mask
    arm = side if sum(chosen(i, mask) == side for i in points) % 2 else 1-side
    word = reduce(xor, (i & ~pivot for i in points if chosen(i, mask) == arm), 0)
    return word | (pivot if chosen(word, mask) != arm else 0)


def supports():
    checked = dependent = failures = 0
    for bits in (2, 3, 4):
        n = 1 << bits
        for count in range(1, min(n, 5)+1):
            for points in combinations(range(n), count):
                if any(not reduce(xor, subset) for subset in combinations(points, 4)):
                    dependent += 1
                    continue
                wins = sum(decode(points, mask, side) in points
                           for mask in range(1, n) for side in (0, 1))
                target = (0, 1, F(1, 2), F(3, 4), F(1, 4), F(5, 16))[count]
                assert wins >= 2*(n-1)*target
                checked += 2*(n-1)
                failures += (decode(points, 1, 1) not in points)
    assert decode((), 1, 1) == 0
    assert decode((2, 4), 1, 1) not in (2, 4)
    assert decode((0, 1), 1, 1) == 1   # A false odd mark at 1 can hide the true 0.
    print("Independent paths, dependent sets, fixed-bit failures", checked, dependent, failures)
    physical = (0, 1, 2**11, 2**17-1, 2**22, N-2, N-1)
    masks = [sum(1 << j for j in combo) for combo in combinations(range(BITS), 3)]
    for i in physical:
        assert all(decode((i,), s, 1) == i for s in masks)
    extra = 0
    for k in (2, 3):
        for points in combinations(physical, k):
            wins = sum(decode(points, s, 1) in points for s in masks)
            total = sum(profile_three((x ^ y).bit_count()) for x, y in combinations(points, 2))
            separated = sum(len({chosen(i, s) for i in points}) == 2 for s in masks)
            assert separated*(k-1) == total and wins >= separated
            if wins > separated:
                assert k == 2 and 0 in points
                extra += wins-separated
    print("Physical paths and extra zero-pair wins",
          sum(comb(len(physical), k) for k in (1, 2, 3))*len(masks), extra)


def profile_three(d):
    return d*comb(23-d, 2)+comb(d, 3)


def probability_checks():
    checks = bias = 0
    for row in product(range(6), repeat=4):
        if not 1 <= sum(row) <= 6:
            continue
        p = list(row)
        p.remove(max(p))
        # Unnormalized count probabilities on the remaining coordinates.
        prob = [1]
        for x in p:
            prob = [(5-x)*a+x*b for a, b in zip(prob+[0], [0]+prob)]
        assert all((i+1)*prob[i+1] <= 2*prob[i] for i in range(len(p)))
        checks += 1
    for counts in product(range(3), repeat=8):
        total = sum(counts)
        if not total:
            continue
        vector = [sum((-1 if i & (1 << j) else 1)*v for i, v in enumerate(counts))
                  for j in range(3)]
        assert 2*sum(v*v for v in vector) <= 8*max(counts)*total
        bias += 1
    print("Largest-first probability and antipodal controls", checks, bias)


@cache
def mask_polynomial(n, holes):
    """Coefficients of (1+z)^(n-1-holes) packed low degree first."""
    value = 1
    for b in range(n.bit_length()-1):
        if not holes & (1 << b):
            value ^= value << (1 << b)
    return value


def masks(n, s, arm, diagonal=True):
    pivot = s & -s
    first = 0
    code = []
    for j in range(n.bit_length()-1):
        bit = 1 << j
        if s & bit:
            first ^= mask_polynomial(n, bit)
        if bit == pivot:
            continue
        value = 0
        for k in range(n.bit_length()-1):
            other = 1 << k
            if not s & other or (bit == other and not diagonal):
                continue
            term = mask_polynomial(n, bit | other)
            if not arm and other == pivot:
                term <<= pivot
            value ^= term
        code.append((bit, value))
    return first, code


def prefix_visits(n, positions):
    # Sum changes at increments whose carries stop inside each constant run.
    transitions = sum(n >> j if i % 2 == 0 else -(n >> j)
                      for i, j in enumerate(positions))-1
    return n//2+(transitions+1)//2


def ordinary_costs():
    trials = 0
    for bits in (4, 5, 7):
        n = 1 << bits
        for positions in combinations(range(bits), 3):
            mask = sum(1 << j for j in positions)
            for arm in (0, 1):
                starts, flags = masks(n, mask, arm)
                # Bit k encodes the coefficient of the prefix ending at slot n-k-1.
                changes = starts ^ (starts << 1)
                for _, row in flags:
                    changes |= row ^ (row << 1)
                assert (changes % (1 << n)).bit_count() == prefix_visits(n, positions)
                trials += 1
    counts = [prefix_visits(N, pos) for pos in combinations(range(BITS), 3)]
    print("Prefix cost checks and physical min, mean, max", trials, min(counts),
          sum(counts)/len(counts), max(counts))


def interleaved():
    # Coefficient k is one packed address word. Rotating a lane is a binary dilation.
    checks = failures = 0
    for bits in (2, 3, 4, 6):
        n = 1 << bits
        lanes = [0]*n
        for k in range(1, n):
            lanes[k] = 1 if k % 2 else 1 ^ (lanes[k//2] << 1)
        assert all(v < n for v in lanes)
        lanes[0] = n-1  # Add one to every component, changing B to Y.
        for s in range(1, n):
            for beta in (0, 1):
                arm = [chosen(word, s) for word in lanes]
                arm[0] ^= 1-beta
                current = wrong = 0
                for k in range(n):
                    pair = reduce(xor, (lanes[k-i] for i in range(k+1) if arm[i]), 0)
                    correction = lanes[k] ^ (lanes[k//2] if not k % 2 else 0)
                    current ^= pair ^ (s & correction)
                    wrong ^= pair
                    index = n-1-k
                    expected = index if chosen(index, s) == beta else 0
                    assert current == expected
                    failures += wrong != expected
                    checks += 1
    assert failures
    print("Vector lift coefficients, missing-diagonal errors", checks, failures)


def literal():
    rows = wrong = checked = 0
    for bits in (2, 3, 4, 5, 7):
        n = 1 << bits
        for s in range(1, n):
            for arm in (0, 1):
                first, code = masks(n, s, arm)
                _, bad = masks(n, s, arm, False)
                for i in range(n):
                    at = n-1-i
                    assert (first >> at) & 1 == chosen(i, s)
                    assert all((v >> at) & 1 == ((i & j) != 0 and chosen(i, s) == arm)
                               for j, v in code)
                    wrong += any(((v >> at) & 1) != ((i & j) != 0 and chosen(i, s) == arm)
                                 for j, v in bad)
                    rows += 1
    for h in (160, 640, 1120):
        n = 64
        stride = 3*h//16
        last = h//16+stride*(n-1)
        series = convolve(*unary(last), last)
        points = [i for i in range(n) if series[h//16+i*stride] % 2]
        for s in range(1, n):
            first, flags = masks(n, s, 1)
            def read(mask):
                return sum(series[last-k*stride] for k in range(n) if (mask >> k) & 1) % 2
            arm = read(first)
            if not arm:
                _, flags = masks(n, s, 0)
            word = sum(j*read(v) for j, v in flags)
            if chosen(word, s) != arm:
                word |= s & -s
            assert word == decode(points, s, 1)
            checked += 1
    assert wrong
    print("Mask positions, omitted diagonal errors, actual signed products", rows, wrong, checked)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        prices()
    probability_checks()
    supports()
    ordinary_costs()
    interleaved()
    literal()
