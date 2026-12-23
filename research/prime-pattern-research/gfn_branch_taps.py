"""Bound aligned two-window usage on the distinct 16xy power grid."""

from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt, prod

from structure import primes_through


L = 1 << 23
RADIUS, PRIVATE, WIDTH = 16_500_000, 180_000, 1584
LOW, HIGH = 237377*219468, 247389*228725
CUTOFF = 250_000
PRIMES = tuple(p for p in primes_through(2017) if p != 3)
ODD = PRIMES[1:]
BIT = {p: 1 << index for index, p in enumerate(ODD)}
UNIT = 1 << len(ODD)


def axis(low, high, digest):
    keys = []
    for x in range(low, high+1):
        if x % 3 == 0 or x % 16 == 0:
            continue
        value = x
        factors = []
        for p in PRIMES:
            if p*p > value:
                break
            while value % p == 0:
                factors.append(p)
                value //= p
        if value > 1:
            factors.append(value)
        if len(factors) >= 2:
            keys.append((max(factors), x, factors))
    chosen = sorted(sorted(keys)[:2400], key=lambda row: row[1])
    data = b"".join(x.to_bytes(8, "little") for _, x, _ in chosen)
    assert sha256(data).hexdigest() == digest
    assert all(prod(row) == x and max(row) <= 2017 for _, x, row in chosen)
    return [(x, row) for _, x, row in chosen]


def splits(keys, threshold):
    """Collect possible least odd primes above the threshold for each divisor."""
    result = [defaultdict(int), defaultdict(int)]
    for x, factors in keys:
        eligible = [(p, count) for p, count in Counter(factors).items() if p > threshold]
        choices = [[p**e for e in range(count+1)] for p, count in eligible]
        for powers in product(*choices):
            odd = prod(powers)
            mask = UNIT if odd == 1 else BIT[next(p for p in factors if odd % p == 0)]
            result[0][x//odd] |= mask
            if x % 2 == 0:
                result[1][x//(2*odd)] |= mask
    return [sorted(bucket.items()) for bucket in result]


def masks(left, right):
    usable = [0]*CUTOFF
    visits = 0
    for i, j in ((0, 0), (1, 0), (0, 1)):
        for a, x in left[i]:
            for b, y in right[j]:
                h = a*b
                if h >= CUTOFF:
                    break
                # All possible minima of the two selected least-prime indices.
                usable[h] |= (x | y) & ((1 << min(x.bit_length(), y.bit_length()))-1)
                visits += 1
    assert max(usable) < UNIT
    return usable, visits


def panel(left, right, threshold):
    left = left[::109]
    right = right[::97]
    actual, _ = masks(splits(left, threshold), splits(right, threshold))
    expected = defaultdict(int)
    count = 0
    for (x, f), (y, g) in product(left, right):
        divisors = {1}
        for p in f+g:
            divisors |= {d*p for d in divisors}
        for h in divisors:
            if h >= CUTOFF:
                continue
            r = x*y//h
            if r % 4 == 0:
                continue
            least = min(p for p in f+g if p > 2 and r % p == 0)
            if least > threshold:
                expected[h] |= BIT[least]
                count += 1
    assert {i: b for i, b in enumerate(actual) if b} == expected
    print("Panel products, direct divisors, bins", len(left)*len(right), count, len(expected))


def divisor_table(keys):
    result = defaultdict(dict)
    for value, factors in keys:
        divisors = {1: ()}
        for p in factors:
            divisors.update({d*p: support if p == 2 or p in support else support+(p,)
                             for d, support in divisors.items() if d*p % 4})
        for d, support in divisors.items():
            result[value//d][d] = support
    return result


def exact_rows(h, left, right):
    rows = {}
    count = 0
    for d in range(1, isqrt(h)+1):
        if h % d:
            continue
        for a, b in ((d, h//d), (h//d, d)):
            count += len(left.get(a, {}))*len(right.get(b, {}))
            if count > 50_000:
                return None
            for x, sx in left.get(a, {}).items():
                for y, sy in right.get(b, {}).items():
                    if x*y % 4:
                        rows[x*y] = sx+sy
    return rows


def refined(rows, fallback):
    # Each support is a tuple of distinct primes per axis, possibly with overlaps.
    supports = {r: set(s) for r, s in rows.items()}
    assert all(any(p in fallback for p in s) for s in supports.values())
    chosen = {next(iter(s)) for s in supports.values() if len(s) == 1}
    inverted = defaultdict(set)
    for r, s in supports.items():
        if s.isdisjoint(chosen):
            for p in s:
                inverted[p].add(r)
    while inverted:
        prime = max(inverted, key=lambda p: (len(inverted[p]), -p))
        chosen.add(prime)
        for r in inverted.pop(prime):
            for p in supports[r]:
                if p != prime:
                    inverted[p].remove(r)
                    if not inverted[p]:
                        del inverted[p]
    for cover in (chosen, fallback):
        mod = prod(cover)
        assert all(gcd(mod, r) > 1 for r in rows)
    return min(len(chosen), len(fallback))


def coverage(left, right, threshold):
    used, visits = masks(splits(left, threshold), splits(right, threshold))
    extra = sum(p <= threshold for p in ODD)
    worst = max(range(1, CUTOFF), key=lambda h: used[h].bit_count())
    maximum = used[worst].bit_count()+extra
    print("Smaller h, visits, bins, worst h, cap excluding exceptional valuation",
          threshold, visits, sum(map(bool, used)), worst, maximum)
    x, y = divisor_table(left), divisor_table(right)
    caps = []
    seen = 0
    for h, mask in enumerate(used):
        if mask.bit_count()+extra <= 95:
            continue
        fallback = {p for p in ODD if p <= threshold or mask & BIT[p]}
        rows = exact_rows(h, x, y)
        if rows is None:
            print("Fallback", h, len(fallback))
            caps.append((len(fallback), h))
            continue
        seen += len(rows)
        caps.append((refined(rows, fallback), h))
    print("Refined bins, rows, maximum", len(caps), seen, max(caps))
    return max(95, max(caps)[0])


def larger():
    # A prime quotient above sqrt(HIGH/h) is possible only for h >= LOW/(2*2017).
    small = sum(p <= isqrt(HIGH//CUTOFF) for p in ODD)
    start = LOW//(2*2017)
    assert start > CUTOFF
    pmax = isqrt(HIGH//start)
    base = sum(p <= pmax for p in ODD)
    peak = 0
    for a in ODD:
        # The smallest actual scaled quotient is a or 2a, or one of 1 and 2.
        for b in (a, 2*a):
            pool = sum(any(b <= r and r*LOW <= b*HIGH for r in (p, 2*p))
                       for p in ODD if p > pmax)
            peak = max(peak, pool)
    print("Larger h, small cover, far cutoff, small plus prime intervals", small, start,
          base, peak)
    return max(small, base+peak+1)


def det2(a, b):
    return a[0]*b[1]-a[1]*b[0]


def audit():
    # Generate signed one-step continuations of recent and older powers.
    u, v = 512, 512 << 13
    seeds = [(0, 0, 1), (0, 1, 0), (1, 0, 0)]
    for digit in (-1, 0, 1):
        seeds += [(0, 2, digit), (2, 0, digit)]
    outputs = set()
    for a, b in product(seeds, repeat=2):
        for sign, adjust in product((-1, 1), (-1, 0, 1)):
            vec = tuple(x+sign*y for x, y in zip(a, b, strict=True))
            outputs.add((vec[0], vec[1], vec[2]+adjust))
    rows = [(a, b, c, a*v+b*u+c) for a, b, c in sorted(outputs)]
    assert all(abs(a) <= 4 and abs(b) <= 4 and abs(c) < 4 for a, b, c, _ in rows)
    checks = dependent = 0
    for x, y, z in combinations(rows, 3):
        coefs = det2(y, z), det2(z, x), det2(x, y)
        assert max(map(abs, coefs)) <= 32
        first, second, third = coefs
        volume = first*x[2]+second*y[2]+third*z[2]
        value = first*x[3]+second*y[3]+third*z[3]
        assert volume == value and abs(value) < 3*32*4
        if gcd(x[3], y[3], z[3]) >= 3*32*4:
            assert not volume
            dependent += bool(first*second*third)
        checks += 1
    assert 0 < dependent < checks
    print("Signed rows, triples, forced three-term relations", len(rows), checks, dependent)
    # A distant column may separate two highly divisible terminal exponents.
    old, late = 1 << 10, 1 << 30
    assert gcd(late, late+old) == old and (late+old)//old > (1 << 19)
    # With a large coefficient a unique minimum is possible.
    q = 5**8
    assert q*1+(q-1)*q-q*q == 0


def price(cap):
    a = RADIUS+WIDTH+1
    b = PRIVATE+WIDTH+1
    assert 2*a+b+3 <= 4*L-1 and a+b+1 <= 2*L-369
    assert 2*a+1 <= 4*L-1 and a < 3*L-369
    print("Bit bounds, det3 and old-late minor", 2*a+b+3, a+b+1)
    for jobs in (1562424, 1578221):
        steps = min(jobs*PRIVATE, (jobs*RADIUS+cap-1)//cap)
        years = Decimal(steps)/31557600
        print("Jobs, steps, lower price, dense write", jobs, steps,
              round(years*Decimal(".00648008869930816857"), 6),
              round(years*332192806/(8*320_000_000_000), 6))


if __name__ == "__main__":
    xs = axis(237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067")
    ys = axis(219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9")
    panel(xs, ys, 41)
    cap = 1+max(coverage(xs, ys, 41), larger())
    print("Cap including exceptional valuation", cap)
    audit()
    price(cap)
