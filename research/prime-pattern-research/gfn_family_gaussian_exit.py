"""Move a final fourth root into the carry and check a cheaper floor-only control."""

from gfn_discovery_parity_kernel import plan as first
from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_check import (
    GUARD, RATIO, N, BLOCK, LIMIT, R, K, output_limit, paired, nearest, center,
    dot, mont, square, tag, value, nonsquare,
)
from gfn_discovery_parity_grid import VARIABLE, PRIMES, LOW, T
from gfn_inverse_scale import fourth_root
from gfn_discovery_parity_bridge import Bridge
from collections import Counter
from fractions import Fraction as F
from itertools import product
from flint import fmpz
from random import Random
from math import gcd, prod


def direction(q, base):
    beta = fourth_root(q)
    a, b = q, beta
    while b*b > q:
        a, b = b, a%b
    a = b
    b = center(a*beta, q)
    assert a*a+b*b == q and (a*beta-b) % q == 0
    options = []
    for u, v in product(range(-9, 10, 2), repeat=2):
        low, high = a*u-b*v, a*v+b*u
        assert (low*beta-high) % q == 0 and low%2 and high%2
        if pow(low*base, (q-1)//2, q) == 1:
            options.append((low, high))
    assert options
    best = min(options, key=lambda z: (max(map(abs, z)), -z[0]))
    return best


def folded(x, q):
    assert -LIMIT <= x < LIMIT
    return x - q*(x >> 30)


def weighted(x, beta, q):
    """Emulate oriented::times, including exact half ties toward +infinity."""
    w = center(beta, q)
    quotient = nearest(R*w, q)
    assert abs(R*w-q*quotient) <= q//2 and abs(quotient) < LIMIT
    result = x*w-q*((x*quotient+LIMIT) >> 32)
    assert result == x*w-q*nearest(x*quotient, R)
    assert 4*abs(result) <= 3*q and (result-x*beta) % q == 0
    return result


def bounds(q):
    ends = [folded(d*K+i, q) for d in range(-2, 2) for i in (0, K-1)]
    return min(ends), max(ends)


def recenter(p, factors):
    mid = spread = F()
    for k, (q, *_) in zip(factors, p.fields[:5], strict=True):
        lo, hi = bounds(q)
        mid += F(k*(lo+hi), 2*q)
        spread += F(abs(k)*(hi-lo), 2*q)
    change = 2*nearest(mid.numerator, 2*mid.denominator)
    return change, spread+abs(mid-change)


def arms(p):
    pairs = [direction(q, p.s//q) for q, *_ in p.fields[:5]]

    def price(choices):
        return max(recenter(p, bank)[1] for bank in choices)

    patterns = [tuple(zip(*options, strict=True))
                for options in product(*[[(a, b), (b, -a)] for a, b in pairs])]
    return min(patterns, key=price)


MILLION = 10**6
OFFSET = 70*MILLION
MID_CAP = 3*F(max(VARIABLE)-1, 2)*(max(PRIMES)//2)


def projections(v, y, lift, maximum, fixed, max_word):
    """Verify the absolute lift, signed limbs and original output contract."""
    mass = sum(v)
    mu = F(3*T, LOW)
    error = 1+F(mass, 2*BLOCK)+F(mass, 2*BLOCK**2)
    top = mu*y+error
    minimum = 458*RATIO
    eta = error/minimum+top/(2*BLOCK**2)
    level = int(lift+y)
    h = int(maximum)+2
    assert lift+eta < 1 and level <= 13 and h <= 10_800_829
    assert F(mass, 2*BLOCK**2)+F(level, 2*BLOCK)+mu/(LOW-1) < F(4, 65536)
    reciprocal = F(BLOCK**2, minimum)+1
    assert max(top, reciprocal, level*(mu+1)+h) < LIMIT
    hi = mu*BLOCK*13/min(fixed)+1
    assert max(max_word, *v)+max(max(fixed)//2, hi, BLOCK//2) < LIMIT
    assert (mass//2+BLOCK)*BLOCK < 2**63 and top*reciprocal < 2**63
    assert top*BLOCK+mass//2+BLOCK+level*(BLOCK//2) < 2**63
    assert mass+level+2*h < R
    assert (mass+level+2*h)*(max(fixed)//2) < 2**63
    print("Lift with error, level, h, output mass", float(lift+eta), level, h, mass+level+2*h)
    return mass+level+h


def strip():
    """All eleven lower words can use the floor with a single common row bank."""
    fixed = PRIMES[:6]
    assert min(fixed) > K and max(VARIABLE) < 1092*MILLION
    assert prod(fixed) == T and 638*(945*MILLION)**5 < LOW
    ties = different = 0
    for q in PRIMES:
        lo, hi = bounds(q)
        assert lo+hi == q-1 and hi-lo == K-1+3*abs(K-q)
        assert output_limit(q) < q and q % 8 == 1
        beta = fourth_root(q)
        w = nearest(R*center(beta, q), q)
        delta = LIMIT//gcd(w, R)
        for x in sorted({-LIMIT, LIMIT-1, -delta, delta}):
            if x >= LIMIT:
                continue
            t = weighted(x, beta, q)
            other = mont(x*center(R*beta, q), q)
            tie = x*w % R == LIMIT
            assert t == other-q*tie
            ties += tie
            different += t != other
    assert ties == different > 0
    print("Upper product tie probes with changed representative", ties)
    # Sum |K-q| = 5K-sum(q)+2 sum(max(q-K,0)).
    spread = F(5*(K-1)+3*(5*(K-945*MILLION)+10*(max(VARIABLE)-K)), 2)
    assert spread < 3924*MILLION
    f = max(fixed)
    lower = max(bounds(q)[1] for q in VARIABLE)
    assert max(nonsquare(q) for q in VARIABLE) <= 13 and lower < 1338*MILLION
    assert min(bounds(q)[0] for q in fixed) > -30*MILLION
    assert max(bounds(q)[1] for q in fixed) < 1134*MILLION
    # Upper words use a rounded constant product of a signed difference.
    upper = F(3*max(VARIABLE), 4)
    mid = MID_CAP/R
    assert mid < 210*MILLION
    low_radius = (spread*(f//2)+LIMIT*f+f//2)/R
    high_radius = (5*upper*(f//2)+LIMIT*f+f//2)/R
    low_peak = max(40*MILLION, 16*MILLION+mid/2)+low_radius
    high_peak = max(40*MILLION, abs(16*MILLION-mid/2))+high_radius
    peak = max(low_peak, high_peak)
    assert peak < 1164*MILLION
    assert peak*R < 2**63 and max(5*lower*(f//2), 5*upper*(f//2)) < 2**63
    assert max(1134*MILLION+low_radius-40*MILLION, 30*MILLION+low_peak,
               high_peak+F(3*f, 4)) < LIMIT
    v = [int((peak*(q//2)+LIMIT+LIMIT*q)/R) for q in fixed]
    y = sum(F(nonsquare(q)*w, q) for q, w in zip(fixed, v, strict=True))
    radius = F(5*13*lower, min(VARIABLE))
    # For the radius term use the largest radix admitted by ST >= 5450 C².
    lift = GUARD+radius*(F(1, RATIO*458)+F(1, T))
    maximum = 3*GUARD*RATIO*638+3*radius*(1+F(1, LOW))
    print("Universal radii, peak and v sum", float(low_radius), float(high_radius), float(peak), sum(v))
    mass = projections(v, y, lift, maximum, fixed, lower)
    # A preweighted upper forward arm must still decode two added outputs.
    initial = later = 0
    for i, q in enumerate(PRIMES):
        count = mass if i >= 6 else v[i]+2*10_800_829
        magnitude = 2*((count*(q//2)+LIMIT*q)//R)
        initial = max(initial, magnitude)
        for depth in range(1, 17):
            error = magnitude*(q//2)
            if depth % 2:
                magnitude = q+max(q-K, 2*(K-q))+(error+R-1)//R
            else:
                magnitude += (LIMIT*q+error)//R
            later = max(later, magnitude)
        assert 3*q < R
    assert max(initial, later) < LIMIT
    print("Two-word forward bound, next depths, limit", initial, later, LIMIT)
    # Four successive eighth-root phases, independent signed representatives.
    ceiling = F(T, LOW)-GUARD*RATIO*458
    qmin = min(VARIABLE)
    assert 4**4*ceiling**4 < qmin**3*F(qmin-1, qmin)**4
    print("Four-phase independent radius ceiling", float(ceiling))


def rescale(p, i, base):
    q, _, target, _ = p.fields[i]
    residue = R*target*pow((N//8)*base, -1, q) % q
    root = int(fmpz(residue).sqrtmod(q))
    scale = min(root, q-root)
    assert 0 < scale and ((N//8)*scale**2*base-R*target) % q == 0
    p.fields[i] = (q, base, target, scale)


def row_weights(p, parts, j):
    q = p.fixed[j]
    return [center(R**2*x*pow(p.s*p.cofactors[j], -1, q), q) for x in parts]


def midpoint(weights, intervals):
    return F(sum(w*(lo+hi) for w, (lo, hi) in zip(weights, intervals, strict=True)), 2)


def balanced(p, ordinary):
    """Choose one sign vector for all six rows, paying only setup work."""
    centers = [(q-1)//2 for q, *_ in p.fields[:5]]
    scores = []
    bad = [0]*6
    for signs in product((1, -1), repeat=5):
        signed = [s*m for s, m in zip(signs, centers, strict=True)]
        mids = [abs(dot(row, signed)) for row in p.matrix]
        scores.append((max(mids), signs))
        for j, mid in enumerate(mids):
            bad[j] += mid > MID_CAP
    bound, signs = min(scores)
    assert max(bad) <= 4 and bound <= MID_CAP
    result = [k*s for k, s in zip(ordinary, signs, strict=True)]
    for i, k in enumerate(result):
        rescale(p, i, k*(p.s//p.fields[i][0]))
    return result


def bank(p, factors, gaussian):
    parts = [k*(p.s//q) for k, (q, *_) in zip(factors, p.fields[:5], strict=True)]
    shift, radius = recenter(p, factors)
    if not gaussian:
        shift = 0
        radius = sum(F(abs(k)*max(map(abs, bounds(q))), q)
                     for k, (q, *_) in zip(factors, p.fields[:5], strict=True))
    intervals = [bounds(q) for q, *_ in p.fields[:5]]
    rows = []
    for j, q in enumerate(p.fixed):
        weights = row_weights(p, parts, j)
        mid = midpoint(weights, intervals)
        if not gaussian and mid < 0:
            p.cofactors[j] *= -1
            rescale(p, j+5, p.s*p.cofactors[j])
            weights = row_weights(p, parts, j)
            mid = midpoint(weights, intervals)
        assert gaussian or 0 <= mid <= MID_CAP
        anchor = -R**2*shift*pow(p.cofactors[j], -1, q) % q
        if gaussian:
            distance = OFFSET*R-mid-anchor
        else:
            distance = max(40*MILLION*R-mid, 16*MILLION*R-mid/2)-anchor
        bias = anchor+q*nearest(distance.numerator, q*distance.denominator)
        cross = weights[0]*weights[1]+weights[2]*weights[3]-bias
        assert abs(cross) < 2**63
        rows.append((weights, bias))
    if gaussian:
        print("Factors, even shift, radius, uncentered lower bound",
              factors, shift, float(radius), float(radius+abs(shift)-2))
    return parts, shift, radius, rows


def configure(p, gaussian):
    if gaussian:
        low, high = arms(p)
        lower, upper = bank(p, low, True), bank(p, high, True)
        for i, part in enumerate(lower[0]):
            q = p.fields[i][0]
            rescale(p, i, part)
            assert (fourth_root(q)*part-upper[0][i]) % q == 0
    else:
        ordinary = [part//(p.s//q) for q, part, *_ in p.fields[:5]]
        lower = upper = bank(p, balanced(p, ordinary), False)
    p.parts = lower[0]
    p.matrix = [w for w, _ in lower[-1]]
    return lower, upper


def certify(p, banks):
    qs = [q for q, *_ in p.fields]
    caps = [0]*6
    sent = [0]*6
    gaussian = banks[0] is not banks[1]
    max_word = 0
    radius = 0
    for side, (parts, shift, rad, rows) in enumerate(banks):
        ranges = []
        for i, q in enumerate(qs):
            cap = (3*q)//4
            ranges.append(bounds(q) if side == 0 or (gaussian and i < 5) else (-cap, cap))
        max_word = max(max_word, *(max(map(abs, r)) for r in ranges[:5]))
        actual = F(abs(midpoint(parts, ranges[:5])-shift*p.s), p.s)
        actual += sum(F(abs(v)*(hi-lo), 2*p.s)
                      for v, (lo, hi) in zip(parts, ranges[:5], strict=True))
        assert actual <= rad
        radius = max(radius, rad)
        for j, (weights, bias) in enumerate(rows):
            q = p.fixed[j]
            terms = [(w*lo, w*hi) for w, (lo, hi) in zip(weights, ranges[:5], strict=True)]
            low, high = sum(map(min, terms))+bias, sum(map(max, terms))+bias
            assert max(abs(low), abs(high)) < 2**63
            assert max_word+max(map(abs, weights)) < LIMIT
            endpoints = ((low-LIMIT*q)//R, (high+LIMIT*q)//R)
            caps[j] = max(caps[j], *map(abs, endpoints))
            lo, hi = ranges[j+5]
            sent[j] = max(sent[j], q, hi-endpoints[0], endpoints[1]-lo)
    assert max(*caps, *sent) < LIMIT
    # Any predecessor can supply the transfer, including the other half.
    v = []
    for bound, transfer, q in zip(caps, sent, p.fixed, strict=True):
        num = bound*abs(center(p.radix, q))+transfer
        assert num < 2**63
        v.append((num+LIMIT*q)//R)
    y = F(dot(v, list(map(abs, p.cofactors))), p.t)
    guard = GUARD*RATIO*p.radix**2/(p.s*p.t)
    lift = guard+radius*(p.radix+1)/p.t
    print("d, two banks, radius allowed, p and transfer",
          p.d, gaussian, float((1-guard)*p.t/(p.radix+1)), max(caps), max(sent))
    projections(v, y, lift, 3*p.t*lift/p.radix, p.fixed, max_word)


def transport(p, data, row, x, stats):
    parts, shift, _, rows = data
    u = row[:5]
    r = dot(parts, u)-shift*p.s
    assert (x-r) % p.s == 0 and (r-sum(u)) % 2 == 0
    reduced = []
    for j, (weights, bias) in enumerate(rows):
        q = p.fixed[j]
        num = paired(u[:4], weights[:4])+u[4]*weights[4]+bias
        w = mont(num, q)
        assert (w*p.s*p.cofactors[j]-r*R) % q == 0
        stats["omitted bias fails"] += bias % q != 0
        reduced.append(w)
    sent = [w-t for w, t in zip(row[5:], reduced, strict=True)]
    assert max(map(abs, sent)) < LIMIT
    bit = (x-sum(u)) & 1
    stats["retagged"] += (sent[0] ^ bit) & 1
    sent[0] = tag(sent[0], p.fixed[0], bit)
    return r, reduced, sent


def inverse(p, banks, coefficients, image, rng, stats):
    half = len(coefficients)//2
    words = [[] for _ in coefficients]
    for j, (q, base, target, scale) in enumerate(p.fields):
        beta = fourth_root(q)
        step = (N//8)*pow(R, -1, q) % q
        plane = square(image[j]) if image is not None else [x*scale**2 for x in coefficients]
        expected = [x*step % q for x in plane]
        assert all((x*target-y*base) % q == 0 for x, y in zip(coefficients, expected, strict=True))
        changed = j < 5 and banks[0] is not banks[1]
        for i in range(half):
            raw = -beta*expected[i+half] % q
            a = center((expected[i]-raw)*((q+1)//2), q)
            b = center((expected[i]+raw)*((q+1)//2), q)
            if rng.getrandbits(1):
                sign = 1 if a <= 0 else -1
                alt = a+sign*q
                if max(abs(alt+b), abs(b-alt)) < LIMIT:
                    a = alt
                    stats["alternate signs"] += 1
            low = folded(a+b, q)
            delta = b-a
            assert -LIMIT <= delta < LIMIT
            high = folded(delta, q) if changed else weighted(delta, beta, q)
            assert (low-expected[i]) % q == 0
            if changed:
                upper = banks[1][0][j]
                assert (high*upper-coefficients[i+half]) % q == 0
                stats["wrong bank"] += (high*base-coefficients[i+half]) % q != 0
                stats["reversed"] += (high*upper+coefficients[i+half]) % q != 0
            else:
                assert (high-expected[i+half]) % q == 0 and 4*abs(high) <= 3*q
            words[i].append(low)
            words[i+half].append(high)
            stats["words"] += 2
    return [transport(p, banks[i//half], row, x, stats)
            for i, (row, x) in enumerate(zip(words, coefficients, strict=True))]


def replay(p, banks, stats):
    rng = Random(20261224649)
    Bridge(p).check(rng, stats)
    c = p.radix
    limit = int(GUARD*RATIO*c**2)
    for n in (16, 64):
        modulus = c**n+1
        edges = [limit, -limit, 1-limit, limit-1, 0, 1, -1]
        coefficients = edges+[rng.randint(-limit, limit) for _ in range(n-len(edges))]
        image = None
        for a in (1, 3, 3, 1, 3, 1, 1):
            assert max(map(abs, coefficients)) <= limit
            draws = [4, 65532, 32764, 32772]+[8*rng.randrange(8192)+4 for _ in range(n-4)]
            rows = inverse(p, banks, coefficients, image, rng, stats)
            for seam in (0, n//2):
                stats["neighbor at seam"] += rows[seam-1][2] != rows[seam][2]
            outputs = p.project(rows, coefficients, draws, a, stats)
            digits, bits, image = p.emit(outputs, a, stats)
            assert value(digits, c) == a*p.d*value(coefficients, c) % modulus
            assert bits == [x & 1 for x in digits]
            stats["positions"] += n
            coefficients = square(digits)
            assert [x & 1 for x in coefficients] == [
                0 if i & 1 else bits[i//2] ^ bits[i//2+n//2] for i in range(n)]
        stats["connected squares"] += 6


def price():
    total = 230_414_886_974
    boundaries = 1583
    pairs = N//(32*2)
    extra = pairs*5
    assert extra == 4096*8*5 and F(extra, N//32) == F(5, 2)
    for saved in (1, 2):
        lower = 11*pairs*saved
        print("Savings per sum, staged interval %, Gaussian increment %, combined %",
              saved, 100*boundaries*lower/total, 100*boundaries*extra/total,
              100*boundaries*(lower+extra)/total)
    # Two lanes fetch the previous half in each of the two seed warps.
    opposite = []
    for first_row in range(0, 512, 16):
        for lane in range(32):
            idx = ((first_row+lane//2)*4096-2+(lane & 1)) & (N-1)
            if (idx >= N//2) != (first_row >= 256):
                opposite.append((first_row, lane))
    assert opposite == [(0, 0), (0, 1), (256, 0), (256, 1)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable inverse and carry checks")
    strip()
    for gaussian in (False, True):
        counts = Counter()
        for factory in (first, second):
            plan = factory()
            banks = configure(plan, gaussian)
            certify(plan, banks)
            replay(plan, banks, counts)
        assert counts["words"] == 11*counts["positions"]
        assert counts["wrong wrap"] and counts["wrong predecessor"] and counts["alternate signs"]
        if gaussian:
            assert counts["omitted bias fails"] and counts["wrong bank"] and counts["reversed"]
        print("Two banks, controls", gaussian, dict(counts))
    price()
