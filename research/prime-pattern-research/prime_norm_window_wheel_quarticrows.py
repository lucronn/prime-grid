"""Centered quartic squares with optimal integral output observations."""

from collections import Counter
from itertools import product
from math import ceil, exp, expm1, log, log1p
from random import Random

from flint import fmpz_mat

from prime_norm_window_wheel_exponentfold import PRICE, YEAR
from prime_norm_window_wheel_mixedsign import prime
from prime_norm_window_wheel_narrowfold import TRIAL, old, peak
from prime_norm_window_wheel_randomcarry import cycle
from prime_norm_window_wheel_signedfold import divide


START = 83048202
END = START+(1 << 21)
WIDTHS = range(96, 102)
VALUES = range(-63, 64, 2)
SMALL = [p for p in TRIAL if 5 <= p <= 251]
IDENTITY = [tuple(int(i == j) for i in range(4)) for j in range(4)]
SIGNS = [(1,)+x for x in product((1, -1), repeat=3)]
MODES = ("triangle", "sign", "shear", "optimal")


def row(weights, t, v):
    a, b, c, d = weights
    s0 = -c-t*b-v*a
    s1 = -d-t*c-v*b
    s6 = -a-v*c-t*d
    s7 = -b-v*d-t*s6
    return s0, s1, a, b, c, d, s6, s7


def norm(seq):
    # The five consecutive inner products serve both possible inner carries.
    a, b, c, d, e, f, g, h = seq
    maximum = 0
    for _, x, y, z in SIGNS:
        first = abs(a+b*x+c*y+d*z)
        middle = abs(b+c*x+d*y+e*z)+abs(c+d*x+e*y+f*z)+abs(d+e*x+f*y+g*z)
        last = abs(e+f*x+g*y+h*z)
        maximum = max(maximum, middle+max(first, last))
    return maximum


def triangle(seq):
    return max(sum(abs(seq[i+j+carry]) for i, j in product(range(4), repeat=2))
               for carry in (0, 1))


def bounds(limit, v):
    multiplicity = (1, 2, 3, 4, 4, 3, 2, 1)
    cap = [limit//a for a in multiplicity]
    return [min(cap[i+2], (cap[i]+cap[i+3]+cap[i+4])//abs(v)) for i in range(4)]


def optimize(v):
    native = [row(r, 1, v) for r in IDENTITY]
    sheared = native.copy()
    sheared[2] = row((0, 0, 1, 1), 1, v)
    triangle_cap = max(map(triangle, native))
    sign_cap = max(map(norm, native))
    shear_cap = max(map(norm, sheared))
    limit = min(sign_cap, shear_cap)
    catalog = []
    for weights in product(*(range(-b, b+1) for b in bounds(limit, v))):
        if next((x for x in weights if x), 0) <= 0:
            continue
        sequence = row(weights, 1, v)
        if any(abs(x)*m > limit for x, m in zip(sequence, (1, 2, 3, 4, 4, 3, 2, 1))):
            continue
        cost = norm(sequence)
        if cost <= limit:
            catalog.append((cost, sum(map(abs, weights)), weights))
    chosen = []
    for cost, _, weights in sorted(catalog):
        if fmpz_mat(chosen+[weights]).rank() > len(chosen):
            chosen.append(weights)
            if len(chosen) == 4:
                break
    assert len(chosen) == 4 and cost <= limit
    # Independent certificate at one less: all rows lie in a proper hyperplane.
    inverse = fmpz_mat(chosen).inv()
    witness = [inverse[i, 3] for i in range(4)]
    assert any(witness)
    assert all(sum(w*x for w, x in zip(witness, r)) == 0
               for price, _, r in catalog if price < cost)
    return (triangle_cap, sign_cap, shear_cap, cost), chosen


def transform(weights, t):
    return [tuple(a*t**i for i, a in enumerate(w)) for w in weights]


def catalog():
    plans = {}
    stats = Counter()
    for v in VALUES:
        costs, base = optimize(v)
        matrix = fmpz_mat(base)
        stats["det", abs(int(matrix.det()))] += 1
        for t in (1, -1):
            forms = transform(base, t)
            assert max(norm(row(w, t, v)) for w in forms) == costs[-1]
            plans[t, v] = costs, forms
        if v%3 and v != -1:
            stats["sign saved"] += costs[1] < costs[0]
            stats["optimal saved"] += costs[-1] < costs[1]
            stats["beats both"] += costs[-1] < min(costs[1:3])
        if abs(v) <= 11 or abs(v) >= 61:
            print("v, caps, selected", v, costs, base)
    print("rank summary", dict(stats))
    return plans


def shifted(base, a, t, v):
    x = 1 << a
    candidate = x**4+t*x**3+v*x*x+1
    value = base
    for j in range(4*a-2, -1, -1):
        value = value*value % candidate
        change = t if j == 3*a-1 else 0
        if j >= 2*a-1 and (abs(v) >> (j-2*a+1)) & 1:
            change += 1 if v > 0 else -1
        assert -1 <= change <= 1
        if change > 0:
            value = base*value % candidate
        if change < 0:
            value = divide(value, base, candidate) % candidate
    return value


def labels():
    counts = Counter()
    for a, v, t in product(range(2, 8), VALUES, (1, -1)):
        x = 1 << a
        if abs(v) >= x:
            continue
        candidate = x**4+t*x**3+v*x*x+1
        if v in (-1, -3):
            factor = x+t if v == -1 else x-t
            assert candidate % factor == 0
            counts["roots"] += 1
        if candidate % 24 != 17:
            continue
        truth = prime(candidate)
        counts["labels"] += 1
        counts["primes"] += truth
        for base in (3, 6):
            answer = shifted(base, a, t, v)
            assert pow(base, (candidate-1)//2, candidate) == answer
            assert (answer == candidate-1) == truth
            counts["proofs"] += 1
    print("labels", dict(counts))


def scanned_powers():
    stats = Counter()
    for a, t, v, base in product((20, 21), (-1, 1), (-5, 1, 5, 7), (3, 6)):
        x = 1 << a
        modulus = x**4+t*x**3+v*x**2+1
        if modulus % 24 != 17:
            continue
        n = 2
        offsets = [(j*a+n-1)//n for j in range(8*n)]
        radices = [1 << (offsets[j+1]-offsets[j]) for j in range(4*n)]
        digits = [0]*(4*n)
        digits[2*n] = base
        top = 0
        power = base
        for j in range(4*a-2, -1, -1):
            correction = t if j == 3*a-1 else 0
            if j >= 2*a-1 and ((abs(v) >> (j-2*a+1)) & 1):
                correction += 1 if v > 0 else -1
            plain = digits.copy()
            plain[0] -= top
            plain[2*n] -= v*top
            plain[3*n] -= t*top
            raw = old.raw(plain, offsets)
            values = [dot(row(w, t, v), raw[i::n]) for w in IDENTITY for i in range(n)]
            if correction > 0:
                values = [base*y for y in values]
                stats["multiply"] += 1
            first, carry = old.scan(values, radices)
            first[0] -= carry
            first[2*n] -= v*carry
            first[3*n] -= t*carry
            digits, top = old.scan(first, radices)
            assert abs(top) <= 1
            if correction < 0:
                residue = top
                for value, radix in zip(reversed(digits), reversed(radices)):
                    residue = (residue*radix+value)%base
                shift = residue-base if 2*residue > base else residue
                digits[0] += shift
                digits[2*n] += v*shift
                digits[3*n] += t*shift
                high, rem = divmod(top+shift, base)
                for i in reversed(range(4*n)):
                    digits[i], rem = divmod(rem*radices[i]+digits[i], base)
                assert rem == 0
                digits, carry = old.scan(digits, radices)
                top = high+carry
                stats["divide"] += 1
                assert abs(top) <= 1
            power = power*power*pow(base, correction, modulus)%modulus
            value = top*x**4+sum(d << e for d, e in zip(digits, offsets))
            assert (value-power*x**2) % modulus == 0
            stats["steps"] += 1
        assert power == pow(base, (modulus-1)//2, modulus)
        stats["powers"] += 1
        stats["positive"] += power == modulus-1
    print("scanned powers", dict(stats))


def reduce_poly(coefficients, t, v):
    data = list(coefficients)
    for i in reversed(range(4, len(data))):
        data[i-4] -= data[i]
        data[i-2] -= v*data[i]
        data[i-1] -= t*data[i]
    return data[:4]


def dot(left, right):
    return sum(x*y for x, y in zip(left, right))


def controls(plans):
    rng = Random(20261220356)
    stats = Counter()
    for t, v in product((1, -1), (-11, -5, -1, 1, 5, 7, 13, 61)):
        costs, forms = plans[t, v]
        seqs = [row(w, t, v) for w in forms]
        for seq in seqs:
            direct = max(abs(sum(x[i]*y[j]*seq[i+j+c] for i, j in product(range(4), repeat=2)))
                         for x, y, c in product(SIGNS, SIGNS, (0, 1)))
            assert direct == norm(seq)
            stats["forms"] += 1
        for center in range(5):
            shifted_forms = [seq[center:center+4] for seq in seqs]
            assert abs(fmpz_mat(shifted_forms).det()) == abs(fmpz_mat(forms).det())
            stats["center changes"] += 1
        inverse = fmpz_mat(forms).inv()
        canonical = [row(w, t, v) for w in IDENTITY]
        top_row = reduce_poly([0]*6+[1], t, v)
        for n, fractional in product((3, 4), (0, 1, -1)):
            a = 7*n+fractional
            x = 1 << a
            modulus = x**4+t*x**3+v*x*x+1
            positions = [(i*a+n-1)//n for i in range(8*n)]
            halves = [1 << (positions[i+1]-positions[i]-1) for i in range(4*n)]
            for mode, trit in product(range(3), (-1, 0, 1)):
                digits = [-h if mode == 0 else h-1 if mode == 1 else rng.randrange(-h, h)
                          for h in halves]
                raw = old.raw(digits, positions)
                value = sum(d << positions[i] for i, d in enumerate(digits))+trit*x**4
                actual = wrong = 0
                for k in range(n):
                    tile = raw[k::n]
                    observed = [dot(seq, tile) for seq in seqs]
                    assert max(map(abs, observed)) <= costs[-1]*peak(n, a)
                    answer = [int(y) for y in (inverse*fmpz_mat(4, 1, observed)).entries()]
                    assert answer == [dot(seq, tile) for seq in canonical]
                    assert reduce_poly([0, 0]+answer, t, v) == reduce_poly(tile, t, v)
                    for i, seq in enumerate(canonical):
                        correction = 2*trit*dot(seq[4:8], digits[k::n])
                        if k == 0:
                            correction += trit*trit*top_row[i]
                        actual += (answer[i]+correction) << positions[i*n+k]
                        wrong += (observed[i]+correction) << positions[i*n+k]
                    stats["tiles"] += 1
                assert (actual*x*x-value*value) % modulus == 0
                stats["bad basis"] += (wrong*x*x-value*value) % modulus != 0
                stats["wrong center"] += (actual*x-value*value) % modulus != 0
                stats["squares"] += 1
    print("controls", dict(stats))


def check_minima(plans):
    checked = rejected = 0
    forms = set()
    for x, y, h in product(SIGNS, SIGNS, (0, 1)):
        factors = [0]*8
        for i, j in product(range(4), repeat=2):
            factors[i+j+h] += x[i]*y[j]
        forms.add(tuple(factors))
    for v in VALUES:
        costs, chosen = plans[1, v]
        m = abs(v)
        expected = (2*m+5 if v < -1 else 2*m+8)
        if v in (-1, 1, 3, 5):
            expected = {-1: 8, 1: 7, 3: 11, 5: 17}[v]
        assert costs[-1] == expected
        # Project all sign tests into an independently reduced polynomial basis.
        restrictions = []
        for shape in forms:
            poly = reduce_poly(shape[2:], 1, v)
            u, w = shape[:2]
            corrections = (-v*u, -u-v*w, -u-w, -w)
            restrictions.append(tuple(x+y for x, y in zip(poly, corrections)))
        limit = expected-1
        kernel = fmpz_mat(chosen).inv()
        normal = [int(kernel[i, 3]) for i in range(4)]
        assert any(normal)
        ranges = [range(-b, b+1) for b in bounds(limit, v)]
        tests = sorted(restrictions, key=lambda r: sum(map(abs, r)), reverse=True)
        for a, b, c, d in product(*ranges):
            if not (a*normal[0]+b*normal[1]+c*normal[2]+d*normal[3]):
                continue
            checked += 1
            for i, j, k, l in tests:
                if abs(i*a+j*b+k*c+l*d) > limit:
                    rejected += 1
                    break
    assert checked == rejected
    print("independent sign restrictions and excluded rows", len(forms), rejected)


def instructions(t, method):
    # A step (i, d, h) lifts A_i near (h dot A)/d from already known entries.
    if method == "simple":
        return [(0, 1, (0, 0, 0, 0)), (3, 1, (0, 0, 0, 0)),
                (2, 1, (0, 0, 0, t)), (1, 2, (0, 0, t, -1))]
    last = (1, 9, (-t, 0, 4*t, -4)) if method == "ninths" else (1, 8, (0, 0, 3*t, -4))
    return [(0, 1, (0, 0, 0, 0)), (3, 4, (t, 0, 0, 0)),
            (2, 4, (3, 0, 0, 2*t)), last]


def centered(value, numerator, denominator, q):
    z = value % q
    if (value-z) % 2:
        z += q
    return z+2*q*((numerator-denominator*z+denominator*q)//(2*denominator*q))


def lower_certificate():
    examples = [(0, (1, 1, -1, -1), (-1, -1, 1, 1)),
                (1, (-1, 1, -1, -1), (1, 1, -1, 1)),
                (1, (-1, -1, 1, -1), (1, -1, -1, 1))]
    for t in (-1, 1):
        outputs = []
        for h, x, y in examples:
            # Transport the signed witness by X -> tX, including the carry bit.
            raw = [0]*8
            for i, j in product(range(4), repeat=2):
                raw[i+j+h] += t**(i+j+h)*x[i]*y[j]
            # Independent multiplication by X^-2 in the polynomial quotient.
            data = [0]*10
            for i, z in enumerate(raw):
                data[i] -= z
                data[i+1] -= t*z
                data[i+2] -= z
            result = reduce_poly(data, t, 1)
            assert result == [dot(row(w, t, 1), raw) for w in IDENTITY]
            outputs.append(result)
        weighted = [dot(col, (8, 3, 7)) for col in zip(*outputs)]
        assert weighted == [0, 100*t, 0, 0]
        print("triangular certificate", t, outputs, weighted)


def shifted_windows():
    from fractions import Fraction
    methods = (("simple", Fraction(6)), ("dyadic", Fraction(45, 8)),
               ("ninths", Fraction(50, 9)))
    stats = Counter()
    for t, (method, claimed) in product((1, -1), methods):
        steps = instructions(t, method)
        caps = []
        known = set()
        for index, den, vector in steps:
            assert all(not v or j in known for j, v in enumerate(vector))
            residual = [den*int(i == index)-v for i, v in enumerate(vector)]
            caps.append(Fraction(norm(row(residual, t, 1)), den))
            known.add(index)
        assert max(caps) == claimed
        if t == 1:
            print("residuals", method, [str(x) for x in caps])
        # Exhaust all endpoint sign combinations of the two complementary sites.
        height = 2*128**2
        q = int(claimed*height)+1
        q += int(q%2 == 0)
        for digits in product((-128, 127), repeat=8):
            seq = old.raw(digits, [8*i for i in range(16)])
            for offset in range(2):
                block = seq[offset::2]
                exact = [dot(row(w, t, 1), block) for w in IDENTITY]
                answers = [0]*4
                for index, den, vector in steps:
                    numerator = dot(vector, answers)
                    answers[index] = centered(exact[index], numerator, den, q)
                    stats["fixed misses", method] += centered(exact[index], 0, 1, q) != exact[index]
                assert answers == exact
                stats["rows"] += 1
        assert centered(q, 0, 1, q) == centered(-q, 0, 1, q)
    print("lift checks", dict(stats))
    for method, cap in methods:
        length = stop(96, cap)-START
        totals = [prefix(t, 1, length) for t in (-1, 1)]
        eligible = sum(x for x, _ in totals)
        live = sum(mask.count(1) for _, mask in totals)
        score = -expm1(live*log1p(-17*exp(.5772156649015329)/(4*START)))-.002002
        print("extra 96 rows", method, length, eligible, live, score)


def stop(w, cost, capacity=2**128):
    n = w << 14
    lo, hi = START-1, END
    while lo+1 < hi:
        mid = (lo+hi)//2
        if cost*cycle(n, 2*mid) < capacity:
            lo = mid
        else:
            hi = mid
    return hi


def prefix(t, v, length):
    live = bytearray(length)
    for parity in (0, 1):
        if (t*(-1)**parity+v)%3 == 0:
            start = (parity-START)%2
            live[start::2] = bytes([1])*len(range(start, length, 2))
    raw = live.count(1)
    for p in SMALL:
        x = 1
        for j in range(p-1):
            if (x**4+t*x**3+v*x*x+1) % p == 0:
                start = (j-START) % (p-1)
                live[start::p-1] = bytes(len(range(start, length, p-1)))
            x = 2*x % p
    for i in {0, length//2, length-1}:
        a = START+i
        valid = (t*(-1)**a+v)%3 == 0
        valid &= all((pow(2, 4*a, p)+t*pow(2, 3*a, p)+v*pow(2, 2*a, p)+1) % p
                     for p in SMALL)
        assert live[i] == valid
    return raw, live


def supply(plans):
    counts = Counter()
    for (t, v), (costs, _) in plans.items():
        if v%3 == 0 or v == -1:
            continue
        ends = {(w, cap): stop(w, cap)-START for w, cap in product(WIDTHS, set(costs))}
        longest = max(ends.values())
        if not longest:
            continue
        raw, live = prefix(t, v, longest)
        assert raw == (longest+int((t+v)%3 == 0))//2
        cumulative = {j: live.count(1, 0, j) for j in set(ends.values())}
        for w, mode in product(WIDTHS, range(len(costs))):
            length = ends[w, costs[mode]]
            counts[w, mode, "eligible"] += (length+int((t+v)%3 == 0))//2
            counts[w, mode, "screen"] += cumulative[length]
    rate = 17*exp(.5772156649015329)/(4*START)
    needed = ceil(log(.497998)/log1p(-rate))
    print("optimistic required", needed)
    for w in WIDTHS:
        live = [counts[w, mode, "screen"] for mode in range(4)]
        score = max(0, -expm1(live[-1]*log1p(-rate))-.002002)
        price = (75*86400+(needed+1)*(1+(4*START-1)*float(PRICE)*w*128/(144*92)))/YEAR
        print("units eligible optimal, 251 counts, score, floor", w,
              counts[w, 3, "eligible"], live, round(score, 9), round(price, 3))


if __name__ == "__main__":
    plans = catalog()
    labels()
    scanned_powers()
    controls(plans)
    check_minima(plans)
    lower_certificate()
    shifted_windows()
    supply(plans)
