"""Independent price, small product identities and pooled binary path replay."""

from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularcheck import independent_area
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear import universal
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular import rectangle
from structure import primes_through


def row_cost(rows, width):
    """Exact worst number of row intervals queried below this root."""
    @cache
    def descend(offset, length):
        if offset+length <= width:
            return (length-1).bit_length()
        left = length//2
        touched = 1+(offset+left-1)//width
        return touched+max(descend(offset, left), descend((offset+left) % width, length-left))

    return descend(0, rows*width)


def audit_variable(w, area, density, split, weight):
    plans = {
        16: (24, 104, ".500543876221276", [(48, 174762), (27, 155344), (14, 149796),
             (7, 149796), (4, 131072), (2, 131072), (1, 131072), (1, 131072)]),
        19: (24, 102, ".5005377342619225", [(41, 150728), (29, 144631), (16, 131072),
             (8, 131072), (4, 131072), (2, 131072), (1, 131072), (1, 131072)]),
        21: (23, 208, ".500028951308434", [(95, 44150), (54, 38836), (29, 36157),
             (15, 34952), (7, 37449), (4, 32768), (2, 32768), (1, 32768), (1, 32768)]),
        23: (23, 172, ".500155438495003", [(79, 53092), (44, 47662), (24, 43690),
             (12, 43690), (6, 43690), (3, 43690), (2, 32768), (1, 32768), (1, 32768)]),
    }
    if w not in plans:
        return
    calls, total, expected, groups = plans[w]
    base = 9/(4*area*density)
    alpha = base*(1-D(2)**-128)*(1-D(2)**-256)/(332981293*D(".693147181"))
    beta = 2*(D("1.197660572")*65537/65536/
              (split*D(".6232")*D(".6931")/2*(82867653-weight)))**2
    false = base*D(".00006745555")/(332980839*D(".693147180"))
    failure = D(1)
    height = seen = slots = cost = visits = 0
    for index, (m, n) in enumerate(groups):
        if index < len(groups)-1:
            height += 1
            seen += m
            slots += m*n
        else:
            assert m == 1
        assert height+(m*n-1).bit_length() <= calls
        cost = max(cost, seen+row_cost(m, n))
        visits = max(visits, slots+m*n-1)
        chance = n*alpha-n*(n-1)*beta-D(2)**-256
        even, odd = D(1), D(0)
        for _ in range(m):
            even, odd = even*(1-chance)+odd*chance, odd*(1-chance)+even*chance
        failure *= even
    assert seen+1 == total and slots+groups[-1][1] <= 1 << calls
    floor = D(".998")-failure-(1 << calls)*false-256*D(2)**-80
    assert abs(floor-D(expected)) < D("1e-15")
    print("Variable", w, total, float(floor), "exact row and slot maxima", cost, visits)


def audit_prices():
    """Segmented prime enumeration, decimal products and direct probability recursion."""
    small = primes_through(isqrt(1 << 23))
    split = inert = D(1)
    target = {16: (17, 109, 24), 18: (10, 8164, 23), 19: (17, 103, 24), 23: (15, 231, 23)}
    area = independent_area(12, 16)
    area = D(area.numerator)/area.denominator
    bits = 166490646
    weight = 47693
    count = 0
    for w in range(16, 24):
        begin = 5 if w == 16 else 1 << (w-1)
        for lo in range(begin, 1 << w, 32768):
            hi = min(lo+32768, 1 << w)
            flags = bytearray([1])*(hi-lo)
            for p in small:
                if p*p >= hi:
                    break
                offset = max(p*p-lo, -lo % p)
                if offset < len(flags):
                    flags[offset::p] = bytes(1+(len(flags)-1-offset)//p)
            for i in range((1-lo) % 2, len(flags), 2):
                if not flags[i]:
                    continue
                p = lo+i
                if p % 8 in (1, 7):
                    split *= (1-D(1)/p)**2
                    count += 1
                    if w > 16:
                        weight += p.bit_length()
                elif p <= 1024:
                    inert *= 1-D(1)/(p*p)
                    count += 1
        audit_variable(w, area, split*inert, split, weight)
        if w not in target:
            continue
        s, draws, calls = target[w]
        n = 1 << s
        common = 9*n/(4*area*split*inert)
        first = common*(1-D(2)**-128)*(1-D(2)**-256)/((2*bits+1)*D(".693147181"))
        pair = 2*n*(n-1)*(D("1.197660572")*65537/65536/
            (split*D(".6232")*D(".6931")/2*(82867653-weight)))**2 + D(2)**-256
        chance = first-pair
        debit = common*D(".00006745555")/((2*bits-453)*D(".693147180")) + D(2)**-80

        def evaluate(m):
            total = 1-chance
            remaining = m-1
            for power in range(calls-s-1, -1, -1):
                take = remaining-((1 << power)-1)
                assert 1 <= take <= 1 << power
                even = D(1)
                for _ in range(take):
                    even = even*(1-chance)+(1-even)*chance
                remaining -= take
                total *= even
            assert remaining == 0
            return D(".998")-total-m*debit
        before, after = evaluate(draws-1), evaluate(draws)
        assert before < D(".5") <= after
        sizes = [draws-2**(calls-s-1)]+[2**i for i in range(calls-s-2, -1, -1)]
        visits = max(sum(sizes[:i+1])+row_cost(m, n) for i, m in enumerate(sizes))
        assert visits == draws-1+s
        print("Audit", w, weight, count, draws, "per-strip", float(chance), float(debit),
              "floors", float(before), float(after),
              "bits", draws*(2*bits-111490646+128),
              "local digits", count*draws, "slots", n*draws, "row visits", visits)


def add(left, right, sign=1):
    return left[0]+sign*right[0], left[1]+sign*right[1]


def mul(left, right):
    # Basis 1, omega with omega=(1+sqrt(-3))/2.
    a, b = left
    c, d = right
    return a*c-b*d, a*d+b*c+b*d


def conj(x):
    return x[0]+x[1], -x[1]


def divide(a, b):
    x, y = mul(a, conj(b))
    n = mul(b, conj(b))[0]
    assert x % n == y % n == 0
    return x//n, y//n


def eisenstein_gcd(a, b):
    while b != (0, 0):
        n = mul(b, conj(b))[0]
        x, y = mul(a, conj(b))
        quotient = ((2*x+n)//(2*n), (2*y+n)//(2*n))
        a, b = b, add(a, mul(quotient, b), -1)
        assert mul(b, conj(b))[0] < n
    return a


def partner(term, h, t):
    a, b, f, g = term
    z = a*g-b*f
    if z < 0:
        z, g = -z, -g
    u = (b*b+3*g*g)//4
    chi = ((t-z)//2, z)
    common = eisenstein_gcd(chi, (u, 0))
    content = gcd(h, t, z)
    assert mul(common, conj(common))[0] == u*content
    original = ((b-g)//2, g)
    divisor = divide(common, original)
    seed = divide(common, conj(divisor))
    matches = []
    for unit in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)):
        x, y = mul(seed, unit)
        b2 = 2*x+y
        if b2 <= 0 or (x-chi[0]) % 2 or (y-chi[1]) % 2:
            continue
        c, d = conj(divide(chi, (x, y)))
        assert d % 2 == 0
        matches.append((c+d//2, b2, (1 if y > 0 else -1)*d//2, abs(y)))
    assert len(matches) == 1
    return matches[0]


def chi_count(c):
    return sum(1 if i % 3 == 1 else -1 for i in range(1, c+1) if c % i == 0 and i % 3)


def raw_row(series, h):
    slots = defaultdict(list)
    for m in range(1, 2*h//3+1, 2):
        for (a, b), (f, g) in product(series.get(2*h-3*m, ()), series.get(m, ())):
            slots[a*b+3*f*g].append((a, b, f, g))
    return slots


def positive_pairs(norm, first, second):
    if norm <= 0:
        return []
    result = []
    for z in range(1, isqrt(norm//second)+1, 2):
        rest = norm-second*z*z
        r = isqrt(rest//first)
        if r % 2 and first*r*r == rest:
            result.append((r, z))
    return result


def check_terms(h, t, slots, stats):
    norm = h*h-2*t*t
    terms = slots.get(t, ())
    pairs = positive_pairs(norm, 1, 6)
    other = positive_pairs(norm, 4, 3)
    expected = Counter()
    for r, z in pairs:
        if (r+h) % 8 != 4:
            r = -r
        assert (r+h) % 8 == 4
        c = gcd(h, t, z)
        assert c == gcd(h, t, r)
        expected[r, z] = chi_count(c)
        stats["projected bins"] += 1
        stats["square content"] += int(c > 1 and isqrt(c)**2 == c)
        stats["nonsquare content"] += int(isqrt(c)**2 != c)
    actual = Counter()
    fixed = 0
    for a, b, f, g in terms:
        z = a*g-b*f
        r = b*b+3*g*g-h
        assert r*r+6*z*z == norm
        assert (b*t+3*g*z, g*t-b*z) == (a*(r+h), f*(r+h))
        actual[r, abs(z)] += 1
        term = (a, b, f, g)
        paired = partner(term, h, t)
        assert paired in terms and partner(paired, h, t) == term
        fixed += int(term == paired)
        stats["involution terms"] += 1
        stats["nonfixed"] += int(term != paired)
        stats["negative determinant"] += int(z < 0)
    assert expected == actual
    assert fixed == sum(count % 2 for count in expected.values())
    assert fixed % 2 == len(terms) % 2
    assert len(pairs) % 2 == len(other) % 2
    if norm > 0:
        half = sum(norm % i == 0 for i in range(1, isqrt(norm)+1))
        assert half % 2 == len(pairs) % 2
        stats["positive norms"] += 1
    stats["content changes"] += len(terms) % 2 != len(pairs) % 2
    stats["slots"] += 1
    return len(pairs) % 2


def trim(block, h, size):
    return [t for t in block if 2*abs(t) < h and 8*(h*h-2*t*t) >= size*size//2
            and h*h-2*t*t < size*size//2]


def small_grids():
    stats = Counter()
    sample, records = [], []
    for d, wheel in ((16, 1), (32, 1), (64, 1), (16, 5)):
        size = 12*d*wheel
        terms = universal(2*size)
        selected = {1: [], 7: []}
        for h in range(1, size, 2):
            if h % 8 not in (1, 7):
                continue
            lo, hi = rectangle(2*h//size, 1, 1)
            stride = (hi-lo)*size//8
            slots = raw_row(terms, h)
            wrong = Counter()
            for row in slots.values():
                for a, b, f, g in row:
                    wrong[a*b+f*g] += 1
            for edge in (lo, -hi):
                first = edge*size//4
                for t in range(first+1, first+stride, 4):
                    norm = h*h-2*t*t
                    if norm % (2*d) != d-1 or norm % 3 != 1 or gcd(norm, wheel) != 1:
                        continue
                    block = (t, t+stride)
                    clipped = trim(block, h, size)
                    word = []
                    for v in block:
                        bit = check_terms(h, v, slots, stats)
                        stats["omitted cube"] += wrong[v] % 2 != len(slots[v]) % 2
                        if h*h > 2*v*v:
                            selected[h % 8].append((h, v, tuple(slots[v])))
                        word.append(bit if v in clipped else 0)
                    if size <= 384:
                        records.append((h, block, clipped, word))
                    stats["blocks"] += 1
        for candidates in selected.values():
            assert len(candidates) >= 24
            sample.extend(candidates[:12]+candidates[-12:])
    # Scaling a primitive label by 5 and 25 probes both content cases.
    for factor in (5, 7, 25, 49):
        h, t = 9*factor, factor
        check_terms(h, t, raw_row(universal(2*h), h), stats)
    assert all(stats[key] for key in ("content changes", "negative determinant", "omitted cube",
                                     "square content", "nonsquare content", "nonfixed"))
    print("Joint bins", dict(stats))
    return sample, records


def find_one(bits, lengths, stats):
    position = 0
    calls = 0
    for length in lengths[:-1]:
        calls += 1
        if sum(bits[position:position+length]) % 2:
            break
        position += length
    else:
        length = lengths[-1]
    end = position+length
    held_odd = sum(bits[position:end]) % 2
    while end-position > 1:
        middle = (position+end)//2
        calls += 1
        if sum(bits[position:middle]) % 2:
            end = middle
        else:
            position = middle
    if held_odd:
        assert bits[position]
    stats["peak calls"] = max(stats["peak calls"], calls)
    return held_odd


def word_tests(records):
    stats = Counter()
    for mask in range(1 << 16):
        bits = [(mask >> j) & 1 for j in range(16)]
        find_one(bits, (8, 4, 2, 2), stats)
        stats["patterns"] += 1
    for mask in range(1 << 13):
        bits = [(mask >> j) & 1 for j in range(13)]
        held = find_one(bits, (6, 3, 2, 2), stats)
        assert held == any(sum(bits[i:j]) % 2 for i, j in ((0, 6), (6, 9), (9, 11), (11, 13)))
        stats["unequal patterns"] += 1
    assert stats["peak calls"] == 4
    # The sparse progression mask is multiplied by two independent odd-square series.
    target = 384**2
    for a, b in ((1, 6), (4, 3)):
        unary = 0
        for i in range(1, isqrt(target//a)+1, 2):
            unary ^= 1 << (a*i*i)
        full = 0
        for j in range(1, isqrt(target//b)+1, 2):
            full ^= unary << (b*j*j)
        for start in range(0, len(records), 4):
            batch = records[start:start+4]+[records[start]]
            mask = 0
            direct = 0
            for h, block, clipped, word in batch:
                for v in clipped:
                    mask ^= 1 << (target-h*h+2*v*v)
                direct ^= sum(word) % 2
            result = 0
            while mask:
                bit = mask & -mask
                result ^= (full >> (target-bit.bit_length()+1)) & 1
                mask -= bit
            assert result == direct
            stats["pooled coefficients"] += 1
    for p in (D(".01"), D(".1"), D(".4")):
        even = D(1)
        direct = D(1)
        for i in range(1, 17):
            even = even*(1-p)+(1-even)*p
            assert even == (1+(1-2*p)**i)/2
            if i in (1, 2, 4):
                direct *= even
        assert abs((1-p)*direct-(1-p)*(1-(1-2*p)**8)/(16*p)) < D("1e-50")
        assert 1-p > (1-p)**2
        stats["shared-row counterexamples"] += 1
    print("Binary pooling", dict(stats))


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 64
        audit_prices()
        samples, records = small_grids()
        word_tests(records)
