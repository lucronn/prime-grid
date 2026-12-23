"""Supply and complete-period controls for two-variable generalized Fermat bases."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, isqrt

from flint import fmpz_mat, fmpz_poly, nmod_mat

from gfn_shift_four import SIZE, axis
from gfn_symmetric_grid import digest


LOW = 52_097_788_600
HIGH = 56_583_591_575
WIDTH = HIGH - LOW
QUOTAS = (1_562_424, 1_578_221)
HASHES = (
    "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067",
    "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9",
)


def mixed(x, y):
    """Count rows by occupancy if the x²y² coefficient has modulus at least 1/4."""
    @cache
    def dx(h):
        return min(x[i+h]-x[i] for i in range(SIZE-h))

    @cache
    def dy(h):
        return min(y[i+h]-y[i] for i in range(SIZE-h))

    for first, second in ((dx, dy), (dy, dx)):
        cap = 4*WIDTH // first(169)**3
        assert all(second(181//k)**k > 2**k*cap for k in (1, 2, 3))
        print("Third difference, opposite spacings", cap, [second(181//k) for k in (1, 2, 3)])
    cap = 4*WIDTH // dx(217)**3
    print("Maximum constant third difference", dx(217), cap)

    def upper(t):
        if t <= 2:
            return SIZE
        step = dx((t-1)//2)
        # Six times an upper bound on |A2|, rounded upward.
        bound = (6*WIDTH + step**2 - 1)//step**2 + 3*cap*(5004-step)
        lo, hi = 0, SIZE
        while hi > lo+1:
            middle = (lo+hi)//2
            if 6*dy(middle)**2 > 8*bound:
                hi = middle
            else:
                lo = middle
        return min(SIZE, 2*hi)

    for t, limit in ((150, 650), (500, 450)):
        left, right = dx((t-1)//2), dy(limit//2)
        margin = (right**2 - 4*cap*5004)*left**2 - 8*WIDTH
        print("Two-cut certificate", t, limit, left, right, margin)
        assert margin > 0
    assert 149*SIZE + 350*650 + 1901*450 == 1_440_550 < min(QUOTAS)
    counts = [upper(t) for t in range(1, SIZE+1)]
    assert counts == sorted(counts, reverse=True)
    print("Total marked cells ceiling", sum(counts))
    print("Heavy cut counts", [(t, counts[t-1]) for t in
                               (1, 25, 50, 100, 150, 200, 250, 300, 400, 500, 600, 1000, 1600, 2200)])


def supply():
    x, _ = axis(237377, 247389)
    y, _ = axis(219468, 228725)
    assert (digest(x), digest(y)) == HASHES
    assert (x[0]*y[0], x[-1]*y[-1]) == (LOW, HIGH)

    @cache
    def span(h):
        return min(values[i+h] - values[i] for values in (x, y) for i in range(SIZE-h))

    def heavy(rows, samples):
        # Minimum number of rows reaching this occupancy at the given quota.
        return (rows - (samples-1)*SIZE + SIZE-samples) // (SIZE-samples+1)

    def first_length(k):
        for h in range(1, SIZE):
            if span(h)**k > WIDTH * 2**(k-1):
                return k*h + 1
        raise AssertionError("no sufficient spacing")

    assert span(149)**4 > 8*WIDTH
    for quota in QUOTAS:
        assert heavy(quota, 600) > 32
        assert all(first_length(k) <= 600 for k in range(4, 33))
        need = 0
        for k in range(4, SIZE):
            length = first_length(k)
            need = max(need, length)
            if need > SIZE or heavy(quota, need) <= k:
                break
        print("quota, heavy at 600, last degree, first failed requirement",
              quota, heavy(quota, 600), k-1, need, heavy(quota, need))
        previous = max(first_length(d) for d in range(4, k))
        print("previous length, heavy, binding degrees", previous, heavy(quota, previous),
              [d for d in range(4, k) if first_length(d) == previous])
    print("Minimum spans", {h: span(h) for h in (87, 116, 149, 174, 176, 217)})
    print("Degree four threshold", first_length(4), span((first_length(4)-1)//4-1),
          span((first_length(4)-1)//4))
    assert heavy(QUOTAS[0], 350) >= 354
    for k in range(4, 33):
        assert factorial(k)*span(349//k)**k > WIDTH*2**(k-1)
    cubic = lambda h: 4*WIDTH // (6*span(h)**3)
    assert cubic(116) <= 47 and 354 > 3*(2*cubic(116)+1)
    assert QUOTAS[0] > SIZE*651 and cubic(217) <= 6
    assert max(abs(v-c) for a, c in ((x, 242383), (y, 224097)) for v in a) <= 5004
    quadratic = WIDTH//span(174)**2 + 3*cubic(217)*5004
    assert 2*quadratic < span(176)**2
    print("Integral cubic and quadratic caps", cubic(116), cubic(217), quadratic)

    # Nonuniform gaps. The minimum product denominator is central.
    prefix = [1]
    for h in range(1, 659):
        prefix.append(prefix[-1]*span(h))
    for k in range(107, 126):
        score = sum(Fraction(1, prefix[i]*prefix[k-i]) for i in range(k+1))
        score *= Fraction(WIDTH*factorial(k), 2)
        assert (score < 1) == (k >= 108)
        if k <= 108:
            print("Nonuniform bound", k, float(score))
    for k in range(126, 659):
        assert WIDTH*factorial(k)*(k+1) < 2*prefix[k//2]*prefix[(k+1)//2]
    assert all(first_length(k) <= 509 for k in range(4, 108))
    assert 10000*(x[-1]-x[0]) + y[-1]-y[0] < WIDTH and y[-1]-y[0] < 10000
    for quota in QUOTAS:
        k = next(k for k in range(SIZE) if k*(2*SIZE-k) >= quota)
        total = (quota-1)//SIZE
        assert heavy(quota, 509) > 107
        assert heavy(quota, k) > k-1 and heavy(quota, k+1) <= k
        assert k-1 <= total <= 658
        assert all((total-j)*SIZE + (SIZE-total+j)*j < quota for j in range(108, total+1))
        print("Sharp caps, bidegree and total", quota, k-1, total,
              "next supplies", k*(2*SIZE-k), (total+1)*SIZE)
    mixed(x, y)
    offsets = [v-242383 for v in x if abs(v-242383) <= 2000]
    chosen = []
    for value in sorted(u**3 - 3_000_000*u for u in offsets):
        if not chosen or value > chosen[-1] + y[-1]-y[0]:
            chosen.append(value)
    bottom = 54_340_690_087 + chosen[0] + y[0]-224097
    top = 54_340_690_087 + chosen[-1] + y[-1]-224097
    assert LOW <= bottom < top <= HIGH and len(chosen)*SIZE >= max(QUOTAS)
    print("Cubic witness", len(offsets), len(chosen), len(chosen)*SIZE, bottom, top,
          min(b-a for a, b in zip(chosen, chosen[1:])))

    for k in (2, 3):
        h = (min(QUOTAS)-1)//k
        assert factorial(k)*h**k > 36*WIDTH*2**(k-1)
        print("Composition spacing test", k, h, factorial(k)*h**k, 36*WIDTH*2**(k-1))


def differential(poly, t):
    """Matrix of f(U_y - V_x) - U f_y + V f_x on numerator pairs."""
    d = max(i+j for i, j in poly)
    f = dict(poly)
    f[0, 0] = f.get((0, 0), 0) - t
    columns = []
    for side in (0, 1):
        for i in range(d):
            for j in range(d-i):
                column = Counter()
                for (a, b), c in f.items():
                    if side == 0 and j != b:
                        column[i+a, j+b-1] += c*(j-b)
                    if side == 1 and i != a:
                        column[i+a-1, j+b] += c*(a-i)
                columns.append(column)
    return [[col[i, j] for col in columns] for i in range(2*d-1) for j in range(2*d-1-i)]


def minor(poly):
    """Select independent rows and columns at t=2, then interpolate over the integers."""
    sample = 2
    rows = differential(poly, sample)
    r = len(rows[0])-1
    if fmpz_mat(rows).rank() < r:
        sample = 1
        rows = differential(poly, sample)
    chosen = []
    for i, row in enumerate(rows):
        if fmpz_mat([rows[a] for a in chosen]+[row]).rank() > len(chosen):
            chosen.append(i)
    assert len(chosen) == r

    def det(t, skip):
        matrix = differential(poly, t)
        return int(fmpz_mat([matrix[i][:skip]+matrix[i][skip+1:] for i in chosen]).det())

    omitted = next(i for i in range(r+1) if det(sample, i))
    values = [det(t, omitted) for t in range(r+1)]
    polynomial = fmpz_poly([0])
    basis = fmpz_poly([1])
    for k in range(r+1):
        assert values[0] % factorial(k) == 0
        polynomial += basis*(values[0]//factorial(k))
        basis *= fmpz_poly([-k, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    assert polynomial(sample) and polynomial(-3) == det(-3, omitted)
    return polynomial


def field_controls():
    maps = [
        ({(1, 0): 1, (0, 1): 1}, ()),
        ({(1, 1): 1}, (0,)),
        ({(2, 0): 1, (0, 1): 1}, ()),
        ({(2, 1): 1, (1, 0): -1}, (0,)),
        ({(3, 0): 1, (0, 3): 1}, (0,)),
        ({(2, 1): 1, (0, 1): -1, (1, 0): 3}, (-3, 3)),
    ]
    power = {(2, 0): 1}
    assert all(fmpz_mat(differential(power, t)).rank() < 5 for t in (-1, 0, 1))
    tests = []
    for poly, bad in maps:
        m = minor(poly)
        d = max(i+j for i, j in poly)
        r = d*(d+1)-1
        for t in range(-5, 6):
            assert (fmpz_mat(differential(poly, t)).rank() < r) == (t in bad)
        tests.append((poly, bad, d, m))
    print("Toy minors", [str(m) for _, _, _, m in tests])
    # Compute each finite-field histogram once, before testing several powers.
    primes = [q for q in range(17, 258, 4) if all(q % a for a in range(2, isqrt(q)+1))]
    for exponents in ((2, 4, 8), (16, 32, 64)):
        checks = Counter()
        for q in primes:
            levels = [n for n in exponents if (q-1) % (2*n) == 0]
            if not levels:
                continue
            assert nmod_mat(differential(power, 0), q).rank() < 5
            histograms = [Counter() for _ in maps]
            for x, y in product(range(q), repeat=2):
                values = (x+y, x*y, x*x+y, x*x*y-x, x**3+y**3, (x*x-1)*y+3*x)
                for counts, z in zip(histograms, values, strict=True):
                    counts[z % q] += 1
            for (poly, bad, d, m), counts in zip(tests, histograms, strict=True):
                for t in range(q):
                    rank = nmod_mat(differential(poly, t), q).rank()
                    defect = rank < d*(d+1)-1
                    assert defect == (t in {z % q for z in bad})
                    assert not defect or m(t) % q == 0
                    if not defect:
                        assert counts[t] >= q+1-isqrt(((d-1)*(d-2))**2*q)-d*d
                    checks["fibers"] += 1
                for n in levels:
                    roots = [t for t in range(q) if pow(16*t, n, q) == q-1]
                    assert len(roots) == n and sum(histograms[1][t] for t in roots) == n*(q-1)
                    hit = sum(counts[t] for t in roots)
                    checks["periods"] += 1
                    checks["strict_gains"] += hit < n*(q-1)
                    checks["strict_losses"] += hit > n*(q-1)
                    pencil = fmpz_poly([1]+[0]*(n-1)+[16**n])
                    result = int(pencil.resultant(m))
                    common = sum(m(t) % q == 0 for t in roots)
                    assert result and result % (q**common) == 0
                    checks["common"] += common
                    if bad == (-3, 3) and q == 17 and n == 8:
                        assert {-3 % q, 3} <= set(roots) and common >= 2
                        print("Double exception", q, n, common, result % (q*q))
            # Separately forced controls, outside the original comparison.
            for n in levels:
                a = next(t for t in range(q) if pow(16*t, n, q) == q-1)
                poly = {(2, 1): 1, (0, 1): -1, (1, 0): a}
                m = minor(poly)
                for root in (-a, a):
                    assert pow(16*root, n, q) == q-1
                    assert nmod_mat(differential(poly, root), q).rank() < 11
                    assert m(root) % q == 0
                result = fmpz_poly([1]+[0]*(n-1)+[16**n]).resultant(m)
                assert result and result % (q*q) == 0
                checks["forced_pairs"] += 1
        print("Powers", exponents, dict(checks))
        assert checks["strict_gains"] and checks["strict_losses"]
        assert checks["common"] == (4 if 2 in exponents else 0)
        assert checks["forced_pairs"]*len(tests) == checks["periods"]


def bound():
    # Integer ceilings also cover 36G in the full integer-valued case.
    L = 2**23
    B = 2**79
    K = B//(2*L)
    height = 36*16*HIGH*5005**6
    assert height < 2**124
    assert 3*(height+36) < 2**126
    assert factorial(11)*2**(126*11) < 2**1412
    pairs = (1412+44)*L//79
    # Lower rounding of the square root keeps the estimate outward.
    good = Fraction(2, isqrt(2*L*(K-1))) + Fraction(7, 4*L*(K-1))
    rare = Fraction(pairs, B)
    limit = (good+rare)*B/(B-L)
    print("Height bits, bad pairs, good log, rare log, total log",
          height.bit_length(), pairs, float(good), float(rare), float(limit))
    assert limit < Fraction(2573, 10**15)
    log_k = 110*sum(Fraction(1, j*3**j) for j in range(1, 20, 2))
    first = 12*(1+Fraction(1, 3*B))/(isqrt(B)*log_k)
    second = 28*(1+Fraction(1, 2*B))/(B*log_k)
    refined = (first+second+rare)*B/(B-L)
    print("Brun-Titchmarsh upper log", float(refined))
    assert refined < Fraction(4052, 10**16)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof checks")
    supply()
    bound()
    field_controls()
