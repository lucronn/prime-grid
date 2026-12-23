"""Ordinary intersection of positive norm supports on one fixed wheel."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, lcm

import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_ordered as ordered
import prime_norm_window_wheel_precision as precision


getcontext().prec = 65
PI = D("3.14159265358979323846264338327950288419716939937510")
FORMS = (8, 4, 7, 11, 19, 43, 67, 163)
Y = D(2)**25
LOG_X = D(2*caps.R)*D(2).ln()
BASE = ordered.rates(D, 63)
MULTIPLIER = (BASE[2]-caps.PU+caps.PL)/(caps.PU*(1+D(2)**-91)).sqrt()
ORIGINAL = (20, 268536)


def log_gamma(alpha):
    # Stirling with the sign of the next term, after shifting to 16+alpha.
    z = 16+alpha
    low = (z-D(".5"))*z.ln()-z+(2*PI).ln()/2+1/(12*z)-1/(360*z**3)
    low -= sum((j+alpha).ln() for j in range(1, 16))
    return low-D("1e-47"), low+1/(1260*z**5)+D("1e-47")


@cache
def density(forms):
    alpha = D(1)/2**len(forms)
    rho = sum(D(d).ln() for d in forms)/2
    if 4 in forms and 8 in forms:
        rho -= D(2).ln()/2
    y = Y.ln()
    a = (1+alpha)/(8*PI)
    b = (1+alpha)*(1/(4*PI)+6/y)+(1/(2*PI)+3/y)*rho
    delta = D(".49999")
    error = (-delta*y).exp()*((a*y+b)*(1+1/delta)+a/delta**2)
    error += 2*(-2*delta*y).exp()/(2*delta)
    gamma_lo, gamma_hi = log_gamma(alpha)
    normalized = D(2*caps.R+1)/(2*caps.R)
    base_lo, base_hi = caps.P0*normalized, caps.P1*normalized
    low = ((1-alpha)*(base_lo.ln()-(1+705/LOG_X).ln())-gamma_hi-error).exp()
    high = ((1-alpha)*base_hi.ln()-gamma_lo+error).exp()
    assert 2*Y**D(".00001")*y*(1+y) < 700
    assert lcm(*forms) < 2**33 and error < D(".0026")
    assert (base_hi*LOG_X) < 31 and high < D(".001")
    return low-D(2)**-59, high+D(2)**-59, rho, error


def rate_tuple(low, high):
    pad = high*(1+D(2)**-91)
    return low, high, high-low+MULTIPLIER*pad.sqrt(), pad*(high+BASE[8])


@cache
def rates(k, number):
    lo, hi, _, _ = density(FORMS[:k])
    if k == 1:
        assert lo < caps.OL < caps.OU < hi
        return tuple(map(number, BASE))
    return tuple(map(number, (*BASE[:4], *rate_tuple(lo, hi), *BASE[8:])))


def first(g, length, rates, scalar=False):
    pl, pu, dp, ep, ol, ou, do, eo, delta, errors = rates
    pad = 1+D(2)**-91 if isinstance(pu, D) else 1.0
    x = length*pl
    mixed = pad*(ou*pu+delta*ordered.root(ou*pu))
    lost = comb(length, 2)*mixed
    bound, spread = ou, do
    if scalar:
        lost *= 2
        bound, spread = pu, dp
    success = x-lost
    if success <= 0:
        return -1
    prime_dev = length*dp
    rms = (prime_dev+ordered.root(prime_dev**2+4*x*lost))/2
    assert rms*rms <= prime_dev**2+2*x*lost+type(rms)(1e-16)
    t = length*bound+rms*length*spread/success
    geometric = (1-(1-t)**g)/t if t <= 1 else 1
    return success*geometric-errors


def pair_control(row):
    # Every prime missed by the first-hit policy has an earlier composite.
    g, length = row["g"], row["length"]
    n = g*length
    pl, pu, dp, ep, ol, ou, do, eo, delta, errors = row["rates"]
    low, high = max(0, ol-pu), ou-pl
    drift = rate_tuple(low, high)[2]
    within = (1+D(2)**-91)*(high*pu+delta*(high*pu).sqrt())
    cross = high*pu+drift*dp
    return row["net"]-g*comb(length, 2)*within-comb(g, 2)*length**2*cross


def separate(k, g, length):
    """Upper probability of completing every opaque-list certificate, inverted at 1/2."""
    singles = [rate_tuple(*density((d,))[:2]) for d in FORMS[:k]]
    singles[0] = BASE[4:8]

    def lower(width):
        risk = 0
        for lo, hi, _, pair in singles:
            var = width*hi+width*(width-1)*(pair-lo*lo)
            risk += var/(var+(width*lo)**2)
        windows = g*(length+1-width)
        return (1-2*risk)*windows/width, width, risk, windows

    width = max(lower(b) for b in range(100, min(length, 180000)+1, 100))[1]
    out = max(lower(b) for b in range(max(1, width-100), min(length, width+100)+1))
    bound, width, risk, windows = out
    assert bound > 0
    cost = int(bound)+1
    assert risk/(1-D((cost-1)*width)/windows) < D(".5")
    return cost, width


def certify(k, g, length, label):
    values = rates(k, D)
    row = precision.uniform(g, length, values, True)
    row["rates"] = values
    count, net, prior = precision.floor_cost(row, 2, True)
    n = g*length
    assert n <= caps.N and length <= caps.LENGTH
    seed = (166096644+4096*62+3*(g+1)*166+7)//8
    suffixes = separate(k, g, length) if k in (2, 3, 4) else None
    print(label, k, g, length, n, count, float(net), float(prior),
          "K", float(row["mean"]), float(row["var"]), "seed", seed+12,
          "separate", suffixes, "one", float(first(g, length, values)),
          "pairs", float(pair_control(row)), "sec", float((caps.YEAR-caps.CHARGED)/count))
    return count


def prices():
    for k in range(1, 9):
        lo, hi, rho, error = density(FORMS[:k])
        print("rates", k, float(rho), float(error), float(lo), float(hi),
              "ratio", float(hi/caps.PL))
    for k in range(1, 9):
        reference = certify(k, *ORIGINAL, "reference")
        if k == 1:
            assert reference == 4539
            continue
        values = rates(k, float)
        best = None
        best_first = (1e9,)
        for g in range(10, 121):
            longest = min(caps.LENGTH, caps.N//g)
            schedule = (first(g, longest, values), g, longest)
            if schedule[0] >= .5 and g < best_first[0]:
                best_first = g, longest
            if best and g >= best[0]:
                continue
            for n in range(79*65536, caps.N+1, 65536):
                length = n//g
                if length > longest:
                    break
                row = precision.uniform(g, length, values, False)
                score = precision.floor_cost(row, 2, False), g, length
                best = min(best, score) if best else score
        _, g, length = best
        span = 65536//g+2
        top = min(length+span, caps.LENGTH, caps.N//g)
        for size in range(length-span, top+1, 8):
            row = precision.uniform(g, size, values, False)
            best = min(best, (precision.floor_cost(row, 2, False), g, size))
        count = certify(k, *best[1:], "short")
        assert count <= reference
        if best_first[0] > 120:
            print("first missed", k, float(first(120, caps.N//120, rates(k, D))))
            continue
        g, length = best_first
        values = rates(k, D)
        floor = first(g, length, values)
        prior = first(g-1, min(caps.LENGTH, caps.N//(g-1)), values)
        assert prior < D(".5") <= floor
        seed = (166096644+4096*62+3*(g+1)*166+7)//8
        print("first", k, g, length, g*length, float(floor), float(prior),
              seed, float((caps.YEAR-caps.CHARGED)/g))


def scalar_prices():
    for k in range(2, 9):
        values = rates(k, D)
        results = []
        for g in range(10, 121):
            length = min(caps.LENGTH, caps.N//g)
            net = first(g, length, values, True)
            results.append((g, length, net))
            if net >= D(".5"):
                break
        g, length, net = results[-1]
        print("scalar", k, g, length, float(net), float(results[-2][-1]),
              float((caps.YEAR-caps.CHARGED)/g), "tape",
              (166096644+4096*62+3*(g+1)*166+7)//8)


def factor(n):
    factors = {}
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0)+1
            n //= p
    if n > 1:
        factors[n] = 1
    return factors


def chi(d, p):
    value = pow(-d, (p-1)//2, p)
    return -1 if value == p-1 else value


def norm_counts(d, limit):
    out = Counter()
    # Use 4N=(2x+y)^2+d*y^2 for odd discriminants.
    if d % 2:
        for y in range(-isqrt(4*limit//d), isqrt(4*limit//d)+1):
            edge = isqrt(4*limit-d*y*y)
            for u in range(-edge+(edge-y)%2, edge+1, 2):
                out[(u*u+d*y*y)//4] += 1
    else:
        edge = isqrt(limit)
        for x, y in product(range(-edge, edge+1), repeat=2):
            value = x*x+d//4*y*y
            if value <= limit:
                out[value] += 1
    return out


def small_forms():
    limit = 5000
    norms = {d: norm_counts(d, limit) for d in FORMS}
    common = lcm(*FORMS)
    stats = Counter()
    flags = []
    for n in range(3, limit+1, 2):
        if gcd(n, common) > 1:
            continue
        factors = factor(n)
        count = []
        for d, raw in norms.items():
            ideals = 1
            for p, exponent in factors.items():
                ideals *= sum(chi(d, p)**j for j in range(exponent+1))
            assert raw[n] == (4 if d == 4 else 2)*ideals
            stats["norms"] += 1
            if isqrt(n)**2 == n and len(factors) == 1:
                stats["inert squares" if ideals == 1 else "split squares"] += 1
            if isqrt(n)**2 != n:
                assert ideals % 2 == 0
                count.append(ideals//2)
        if not count:
            continue
        flags.append(tuple(c > 0 for c in count[:2]))
        is_prime = len(factors) == 1 and next(iter(factors.values())) == 1
        weight = 1
        for k, c in enumerate(count, 1):
            weight *= c
            odd_factors = sum(e % 2 for e in factors.values())
            assert weight % 2**(k*(odd_factors-1)) == 0
            if weight > 0:
                stats["multiple"] += weight > 1
                stats["prime"] += is_prime
                assert not is_prime or weight == 1
                assert weight % 2 == 0 or odd_factors == 1
    for a, b in zip(flags, flags[1:]):
        stats["wrong rank"] += all(x or y for x, y in zip(a, b)) and not (all(a) or all(b))
    assert all(stats[key] for key in ("split squares", "inert squares", "prime", "multiple", "wrong rank"))
    # The odd characters depend on a square or nonsquare modulo each odd d.
    signs = set()
    for r in range(1, 8, 2):
        dyadic = (r in (1, 3), r in (1, 5))
        for bits in product((False, True), repeat=6):
            value, modulus = r, 8
            for d, bit in zip(FORMS[2:], bits):
                target = next(t for t in range(1, d) if (pow(t, (d-1)//2, d) == 1) == bit)
                value += modulus*((target-value)*pow(modulus, -1, d) % d)
                modulus *= d
            assert gcd(value, common) == 1
            actual = tuple(pow(value, (d-1)//2, d) == 1 for d in FORMS[2:])
            assert value % 8 == r and actual == bits
            signs.add(dyadic+actual)
    assert len(signs) == 256
    print("forms", dict(stats), "patterns", len(signs))


def check_heads():
    cases = forced = skipped = 0
    length = 4
    for lists in product(product((0, 1), repeat=length), repeat=3):
        at = calls = 0
        output = []
        while at < length:
            hits = []
            for flags in lists:
                replies = [i for i in range(at, length) if flags[i]]
                calls += 1
                hits.append(min(replies, default=length))
            if len(set(hits)) == 1 and hits[0] < length:
                output.append(hits[0])
                at = hits[0]+1
            else:
                at = max(hits)
        assert output == [i for i in range(length) if all(row[i] for row in lists)]
        for width in range(1, length+1):
            good = 0
            for start in range(length-width+1):
                end = start+width
                if not all(any(row[start:end]) for row in lists):
                    continue
                for row in lists:
                    for left in range(length):
                        for right in range(left+1, length+1):
                            if left > start or right <= start:
                                continue
                            hit = next((i for i in range(left, right) if row[i]), None)
                            endpoint = right-1 if hit is None else hit
                            if endpoint < start:
                                assert hit is not None
                                skipped += 1
                            else:
                                assert endpoint < end
                                forced += 1
                good += 1
            assert good <= width*calls
        cases += 1
    assert forced and skipped
    print("opaque", cases, forced, skipped)


def check_selectors():
    stats = Counter()
    panels = list(product((0, 1, 2, 4), repeat=3))
    records = []
    for panel in panels:
        prime = panel.count(1)
        hits = sum(bool(w) for w in panel)
        early = sum(sum(bool(x) for x in panel[:i]) for i, w in enumerate(panel) if w == 1)
        word = sum((2*i+1)*w for i, w in enumerate(panel)) % 8
        head = next((w for w in panel if w), 0)
        assert prime-(head == 1) <= early
        assert prime-(prime == hits == 1) <= prime*(hits-1)
        assert word % 2 == prime % 2
        if prime == hits == 1:
            assert word//2 == panel.index(1)
        if word and word % 2 == 0 and not prime:
            stats["even stop"] += 1
        if word % 2 and (word//2 >= 3 or panel[word//2] != 1):
            stats["contamination"] += 1
        stats["cancel"] += bool(hits and not word)
        records.append((prime, hits, int(head == 1), int(prime == hits == 1)))
    for i in (0, 2**19-1):
        assert ((2*i+1) % 2**20)//2 == i

    def geometric(t, g):
        return sum(max(0, 1-t)**j for j in range(g))

    # Two equally likely shared states. Two independent offsets per state.
    for j in range(0, len(records), 4):
        for k in range(0, len(records), 5):
            law = []
            for pos in (j, k):
                row = records[pos], records[-pos-1]
                law.append(tuple(F(sum(z), 2) for z in zip(*row)))
            for scalar in (0, 1):
                m, bound, success = [tuple(row[c] for row in law) for c in (0, 1-scalar, 2+scalar)]
                x = sum(m)/2
                loss = x-sum(success)/2
                assert all((s-x)**2 <= (v-x)**2+2*x*(v-s) for v, s in zip(m, success))
                if sum(success) == 0:
                    continue
                t = sum(s*b for s, b in zip(success, bound))/sum(success)
                for g in (2, 3, 5):
                    expected = sum(s*geometric(b, g) for s, b in zip(success, bound))/2
                    assert expected >= (x-loss)*geometric(t, g)
                    if expected < (x-loss)*geometric(sum(bound)/2, g):
                        stats["wrong independence"] += 1
                    stats["mixture"] += 1
    assert all(stats[key] for key in ("contamination", "cancel", "wrong independence", "even stop"))
    print("policies", dict(stats))


if __name__ == "__main__":
    small_forms()
    check_heads()
    check_selectors()
    prices()
    scalar_prices()
