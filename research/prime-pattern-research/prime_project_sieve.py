"""Exact bounds for decoding a projected norm sum after a short extra sieve."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import ceil, comb, factorial, floor, prod

from prime_cube_compact import (
    CAPS, EPS, H, HEIGHT, INFLATE, SCALE, SLOTS, SQUARE,
    density, exceptions, floors, marker_losses, prefix_data, primes_through,
)

Q = SLOTS
DEPTHS = (0, 24, 25, 26, 28, 30, 32, 36, 40, 44, 45)
CODES = ("circle", "linear", "permuted")
SAMPLING = F(1, 2**80)
EXCESS = (F(".000173") + F(1, 2**100))/2


def newton(r, credit):
    return (-1)**(r-1)*(r-credit*comb(r, 2))


def weighted(row, credit):
    """Rounded-grid one- or two-prime credit, before mark and kernel losses."""
    assert F(2, 3) <= credit <= 1
    low, high = density(row)
    result = F(0)
    for r in range(1, 8):
        coeff = newton(r, credit)
        count = comb(Q, r)
        rejected = exceptions(Q, r, CAPS)
        if coeff >= 0:
            moment = (count-rejected)*(1-EPS)*low**r
        else:
            factor = {2: 0, 5: 12_500, 7: 4_000_000}[r]
            moment = (count*(1+EPS)+factor*rejected)*high**r
        result += coeff*moment
    return result-F(".002002")-F(1, 2**35)


def wheel():
    for row in prefix_data(primes_through(2**20)):
        pass
    assert row[:2] == (1_048_573, 1_510_927)
    ratio = F(row[2], SCALE)
    assert 24 < ratio < ratio*INFLATE < F("24.69230")
    first = weighted(row, F(2, 3))
    last = weighted(row, F(1))
    assert last == floors(Q, row)[0] and first < F(1, 2) < last
    ordinary, alias = marker_losses(Q, row[0], density(row)[1])
    print("mean, primitive, extra marks, aliases", *map(float, (
        Q*density(row)[0], last, ordinary, alias)))
    for c in (F(2, 3), F(5, 6), F(1)):
        for z in range(129):
            value = sum(newton(j, c)*comb(z, j) for j in range(1, 8))
            if z <= 7:
                assert value == (z == 1)+c*(z == 2)
            else:
                tail = z*comb(z-3, 5)*(F(z-2, 6)-c*(z-1)/2)
                assert value == tail < 0
    slope = 3*(last-first)
    print("pair slope, required credit before singleton, aliases, excess",
          float(slope), float(1-(last-ordinary-SAMPLING-F(1, 2))/slope))
    two_cap = comb(Q, 2)*(1+EPS)*density(row)[1]**2
    return last-ordinary-SAMPLING, slope, alias, two_cap


def population(depth):
    if not depth:
        return Q
    log_lo = depth*F(".69314")
    log_hi = depth*F(".69315")
    ratio_low = F("1.781")*(log_lo-1/(2*log_lo))
    ratio_high = F("1.782")*(log_hi+1/(2*log_hi))
    assert ratio_high/24 < 3
    assert F(2**40, factorial(40)) < F(1, 2**119)
    assert 45*40+6-166_096_852 < -120
    assert F(1, 4*Q)+F(1, 2**40) < F(".000173")**2
    return ceil(Q*F("24.69230")/ratio_low)


def loss(h, tries):
    return F(max(0, h+1-tries), h+1)


@cache
def majorants(m, tries):
    """Upper bounds a+b*h+c*binom(h,2) on the finite support."""
    g = [loss(h, tries) for h in range(m+1)]
    polys = {(g[m], F(0), F(0))}
    if m:
        polys.add((F(0), max(g[h]/h for h in range(1, m+1)), F(0)))
    for i, j, k in combinations(range(m+1), 3):
        left = (g[j]-g[i])/(j-i)
        right = (g[k]-g[j])/(k-j)
        c = 2*(right-left)/(k-i)
        b = left-c*(i+j-1)/2
        a = g[i]-b*i-c*comb(i, 2)
        if all(a+b*h+c*comb(h, 2) >= gh for h, gh in enumerate(g)):
            polys.add((a, b, c))
    return sorted(polys)


def upper(m, tries, first, second):
    assert 0 <= first[0] <= first[1] <= m
    assert 0 <= second[0] <= second[1] <= comb(m, 2)
    return min(a+b*first[b >= 0]+c*second[c >= 0] for a, b, c in majorants(m, tries))


def padded(m, tries, available, total):
    assert 0 <= available <= total
    mu = F(m*available, total)
    nu = F(comb(m, 2)*available*(available-1), total*(total-1))
    return upper(m, tries, (mu, mu), (nu, nu))


def permuted(m, tries, y):
    """Condition on the true pair's images, and on the trace intersection."""
    n = Q//2-1
    pairs = n-1
    w2 = min(F(1), F((y-2)*(y-3), (Q-2)*(Q-4)))
    w4 = min(w2, F(prod(y-i for i in range(2, 6)),
                     prod(Q-i for i in (2, 4, 8, 16))))
    lo2 = prod(F(max(0, y-i), Q-i) for i in (2, 4))
    lo4 = prod(F(max(0, y-i), Q-i) for i in (2, 4, 8, 16))
    bad = min(comb(pairs, 2), F(9*pairs, 2))
    scale = F(comb(m, 2), comb(n, 2))
    first = (F(m*pairs, n)*lo2, F(m*pairs, n)*w2)
    second = (scale*(comb(pairs, 2)-bad)*lo4,
              scale*(comb(pairs, 2)*w4+bad*(w2-w4)))
    return upper(m, tries, first, second)


def pair_loss(code, d, tries, y):
    n = 2**d-1
    if tries > n:
        return F(0), F(0)
    if code == "circle":
        pairs = min(comb(y, 2)-1, comb(Q, 2)-Q)
        return padded(n, tries, pairs, Q**2-1), F(n*Q, Q**2-1)
    length = Q//2-1
    inside = F(Q//(2**d)-1, Q-1)
    total = F(0)
    for m, mass in ((n, inside), (n//2, 1-inside)):
        if tries > m:
            continue
        if y == Q:
            # At most m+1 proposals, counting the singleton separately below.
            value = loss(m, tries)
        elif code == "linear":
            value = padded(m, tries, min((y-2)//2, length-1), length)
        else:
            value = permuted(m, tries, y)
        total += mass*value
    return total, F(n, Q-1)


def guarantee(model, code, d, tries, depth):
    base, slope, alias, two_cap = model
    y = population(depth)
    cost, singleton = pair_loss(code, d, tries, y)
    # Below 2/3, debit the difference using [Z=2] <= binom(Z,2) before transfer.
    value = base-slope*min(cost, F(1, 3))
    value -= max(0, cost-F(1, 3))*two_cap
    excess = F(0)
    if depth and tries < 2**d:
        excess = EXCESS*F((2**d-1)*Q, (Q-1)*(tries+1))
    if code == "circle":
        value -= alias
    return value-singleton-excess


def screen_price(depth, labels, stress):
    """Serialized post-processing, all labels survive and all are expanded."""
    assert depth in DEPTHS and labels <= 32
    expand = (30 if stress else 6)*(labels+1)
    if not depth:
        return expand
    counts = {24: 1_077_871, 25: 2_063_689, 26: 3_957_809}
    if depth in counts:
        count = counts[depth]-82_025
    else:
        count = ceil(F("1.25506")*2**depth/(depth*F(".69314")))-82_025
    padded_count = ceil(F(count, 65536))*65536
    tree, step, gen, setup = (4000, 50, 50, 10) if stress else (2000, 10, 10, 5)
    if depth > 26:
        tree *= 2
        step *= 4
        gen *= 2
    ns = padded_count*(27*tree+(350+160*labels)*step)+2**(depth-1)*gen
    return ceil(F(ns, 10**9))+setup+expand


def timing(d, tries, depth, labels=None):
    if labels is None:
        labels = 2**(d+1)
    ell = 1_511_385
    power = HEIGHT-ell
    b, z = H-power-1, power-2
    squares, linear = 2*b+z, 3*b+z
    assert (squares, linear) == (499_800_593, 667_408_381)
    result = []
    for stress in (True, False):
        arithmetic = squares*SQUARE+linear*F(int(stress), 1000)
        remaining = 290*86400-7200-(tries+1)*arithmetic
        result.append(floor(remaining)-screen_price(depth, labels, stress))
    return result


def report():
    model = wheel()
    print("depth, upper survivor fraction, 4-label post-processing seconds, stress")
    for depth in DEPTHS:
        print(depth, f"{population(depth)/Q:.8f}", screen_price(depth, 4, False),
              screen_price(depth, 4, True))
    results = {}
    for code in CODES:
        for d in range(1, 5):
            for t in range(1, 6):
                for depth in DEPTHS:
                    results[code, d, t, depth] = guarantee(model, code, d, t, depth)
    print("code, bits, tries, unscreened, first passing depth, floor, stress/fast seconds")
    for code in CODES:
        for d in range(1, 5):
            for t in range(1, min(5, 2**d)+1):
                zero = results[code, d, t, 0]
                first = next((b for b in DEPTHS if results[code, d, t, b] > F(1, 2)), None)
                line = [code, 46-d, t, f"{float(zero):.9f}", first]
                if first is not None:
                    line.extend([f"{float(results[code, d, t, first]):.9f}", *timing(d, t, first)])
                print(*line)
    for d, t in ((1, 1), (2, 2), (3, 3), (4, 5)):
        print("bits, tries, depth, circle/linear/permuted")
        for b in (0, 24, 25, 26, 28, 30, 32, 36):
            print(46-d, t, b, *(f"{float(results[c, d, t, b]):.9f}" for c in CODES))
    print("comparisons", len(results))


if __name__ == "__main__":
    report()
