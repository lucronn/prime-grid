"""Exact normalized-product filters and truncated-ring certificates."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod

from structure import primes_through, progression_primes


L = 1 << 22
C = 4*L
BITS = 33


def normalized(d, bits, exponent=L):
    scale = 4*exponent
    return (pow(d, exponent, scale << bits)-1)//scale


def signed(d):
    return ((d if d % 4 == 1 else -d)-1) // 4


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def hasse_monomial(exponent, precision):
    """(1+t)^exponent modulo t^precision, for dyadic precision."""
    exponent %= precision
    poly = 1
    while exponent:
        bit = exponent & -exponent
        poly ^= poly << bit
        exponent ^= bit
    return poly


@cache
def lower_masks(length):
    masks = []
    step = 1
    while step < length:
        lower = (1 << step)-1
        offset = 2*step
        while offset < length:
            lower |= lower << offset
            offset *= 2
        masks.append((step, lower))
        step *= 2
    return masks


def order(points, length):
    """Direct Hasse transform by binary Pascal matrices."""
    poly = 0
    for point in points:
        poly ^= 1 << (point % length)
    for step, lower in lower_masks(length):
        poly ^= (poly >> step) & lower
    return v2(poly)


def maximum(axis, length):
    """Maximize order, recording leaves of the paired projection."""
    candidates = {signed(d) % length: [d] for d in axis}
    assert len(candidates) == len(axis)
    result = 0
    while length > 1:
        length //= 2
        pairs = {i: row+candidates[i+length] for i, row in candidates.items()
                 if i < length and i+length in candidates}
        if pairs:
            result += length
            candidates = pairs
        else:
            candidates = {i % length: row for i, row in candidates.items()}
    answer = candidates[0]
    assert order([normalized(d, 18) for d in answer], 1 << 18) == result
    return result, answer


def axis_terms(axis, exponent, length):
    points = [normalized(d, length.bit_length()-1, exponent) for d in axis]
    first = min(map(v2, points))
    low = [point for point in points if v2(point) == first]
    return order(points, length), first, order(low, length)


def subsets(items):
    return [mask for i in range(1, len(items)+1) for mask in combinations(items, i)]


def toy_products(xs, ys, exponent):
    length = 1 << 16
    scale = 4*exponent
    actual, naive = {}, {}
    for x, y in product(xs, ys):
        a, b = (d**exponent//scale for d in (x, y))
        j = (x*y)**exponent//scale
        assert j == a+b+scale*a*b
        actual[x, y] = hasse_monomial(j, length)
        naive[x, y] = hasse_monomial(a+b, length)
    maximum_orders = []
    split_ranks = 0
    for axis in (xs, ys):
        high = max(order([d**exponent//scale for d in mask], length)
                   for mask in subsets(axis))
        assert maximum(axis, 256)[0] == high
        maximum_orders.append(high)
    failed = 0
    for left, right in product(subsets(xs), subsets(ys)):
        a, tx, u = axis_terms(left, exponent, length)
        b, ty, v = axis_terms(right, exponent, length)
        exact = approx = 0
        for key in product(left, right):
            exact ^= actual[key]
            approx ^= naive[key]
        assert v2(exact) == a+b
        assert v2(exact ^ approx) == (scale << (tx+ty))+u+v
        failed += exact != approx
        addresses = [(x*y)**exponent//scale for x, y in product(left, right)]
        cut = 16
        rows = {}
        for address in addresses:
            low, high = address % (1 << cut), address >> cut
            rows.setdefault(low, set()).add(high)
        assert len(rows) == len(set.union(*rows.values())) == len(addresses)
        split_ranks += 1
    print("Toy exponent, axis maxima, approximation failures, split ranks",
          exponent, maximum_orders, failed, split_ranks)


def multiply(poly, other, mask):
    result = 0
    while poly:
        bit = poly & -poly
        result ^= other << (bit.bit_length()-1)
        poly ^= bit
    return result & mask


def gaussian(length, samples):
    """Compute L D L^T with L made of Gaussian binomials at q=1+s."""
    mask = (1 << length)-1
    powers = [hasse_monomial(i, length) for i in range(length)]
    diagonal = [1]
    valuation = 0
    for j in range(1, length):
        valuation += j & -j
        value = multiply(diagonal[-1], powers[j] ^ 1, mask)
        value = multiply(value, powers[j-1], mask)
        if valuation >= length:
            assert value == 0
            break
        assert v2(value) == valuation
        diagonal.append(value)
    width = len(diagonal)
    row = [1]+[0]*(width-1)
    table = {}
    for i in range(length):
        if i in samples:
            table[i] = row.copy()
        for j in range(min(i+1, width-1), 0, -1):
            row[j] = row[j-1] ^ multiply(powers[j], row[j], mask)
    for i in samples:
        weighted = [multiply(d, v, mask) for d, v in zip(diagonal, table[i])]
        for j in samples:
            entry = 0
            for u, v in zip(weighted, table[j]):
                entry ^= multiply(u, v, mask)
            assert entry == powers[i*j % length]
    return width


def expanded_ranks(length):
    """Ranks of the expanded binary map and its multiple by s."""
    width = length*length
    full = (1 << width)-1
    allowed = full ^ (full//((1 << length)-1))
    pivots = {}
    columns = [sum(hasse_monomial(i*j, length) << (length*i) for i in range(length))
               for j in range(length)]
    before = 0
    for power in range(length-1, -1, -1):
        if power == 0:
            before = len(pivots)
        for column in columns:
            value = column
            for _ in range(power):
                value = (value << 1) & allowed
            while value:
                pivot = value.bit_length()-1
                if pivot not in pivots:
                    pivots[pivot] = value
                    break
                value ^= pivots[pivot]
    return len(pivots), len(pivots)-before


def log_five(d, bits):
    """Signed unit index in the order-2^bits principal-unit group."""
    modulus = 1 << (bits+2)
    target = (4*signed(d)+1) % modulus
    value = 1
    base = 5
    index = 0
    for i in range(bits):
        if (target ^ value) & (4 << i):
            value = value*base % modulus
            index |= 1 << i
        base = base*base % modulus
    assert value == target
    return index


def collision(xs, ys):
    prime_columns = progression_primes(2*L, 1 << 32)
    total = 5 << 34
    for x in xs[:128]:
        for other in xs:
            if other <= x:
                continue
            y = total*pow(x, -1, other) % other
            if y not in ys:
                continue
            right = (total-x*y)//other
            if right not in ys:
                continue
            d, e = x*y, other*right
            if any(pow(z << 44, L, p) == p-1 for p in prime_columns for z in (d, e)):
                continue
            assert d+e == total
            assert v2(normalized(d, BITS)-normalized(e, BITS)) == 32
            return x, y, other, right
    raise AssertionError("no surviving 32-bit collision")


def small_alias():
    def circle(n):
        return sum(isqrt(n-a*a)**2 == n-a*a for a in range(1, isqrt(n)+1, 2)) % 2

    original = [1+(2*d)**4 for d in (1, 5)]
    h = 7 << 8
    shifted = [n+(h << 8) for n in original]
    assert [circle(n) for n in original] == [1, 0]
    assert [circle(n) for n in shifted] == [0, 0]
    assert all(n % 9 in (3, 6) for n in shifted)
    assert original[0] == 17 and original[1] == 73*137
    assert order([0, 39, h, 39+h], 2048) == 257


def log_lower(ratio):
    assert 1 <= ratio <= 2
    t = (ratio-1)/(ratio+1)
    return 2*sum(t**i/i for i in range(1, 50, 2))


def endpoint(d, bits, digits):
    # Each upper remainder is below 3^(-50) even at ratio two.
    low2 = log_lower(F(2))
    low10 = 3*low2+log_lower(F(5, 4))
    low = L*(79*low2+log_lower(F(d, 1 << 35)))
    error = F(1, 3**50)
    radius = F(1, 1 << 253)
    for base, width in ((low2, bits), (low10, digits)):
        assert (width-1)*(base+4*error) < low-radius
        assert low+80*L*error+radius < width*base


def initial_cover(xs, ys, constraints):
    absent = (1 << len(ys))-1
    inert = [0]*len(xs)
    once = [0]*len(xs)
    twice = [0]*len(xs)
    checks = 0
    for p, delta in constraints:
        modulus = p*p
        by_first, by_second = {}, {}
        for j, y in enumerate(ys):
            key = pow(y, L, modulus)
            by_first[key % p] = by_first.get(key % p, 0) | 1 << j
            by_second[key] = by_second.get(key, 0) | 1 << j
        for i, x in enumerate(xs):
            target = -(1+delta)*pow(x << 44, -L, modulus) % modulus
            simple = by_first.get(target % p, 0) ^ by_second.get(target, 0)
            if p == 3:
                inert[i] = simple
            else:
                twice[i] |= once[i] & simple
                once[i] |= simple
            if i % 173 == 0:
                for j in range(0, len(ys), 179):
                    value = (1+pow(x*ys[j] << 44, L, modulus)+delta) % modulus
                    assert bool(simple >> j & 1) == (value % p == 0 and value > 0)
                    checks += 1
    pending = []
    for i, x in enumerate(xs):
        missing = absent & ~(inert[i] | twice[i])
        while missing:
            bit = missing & -missing
            pending.append(x*ys[bit.bit_length()-1])
            missing ^= bit
    print("Initial inert, two split, residual, controls",
          sum(map(int.bit_count, inert)), sum(map(int.bit_count, twice)), len(pending), checks)
    return pending


def alias(xs, ys):
    small_alias()
    constraints = [(3, 1), (5, -2), (17, -2), (257, -2), (65537, -2)]
    pending = initial_cover(xs, ys, constraints)
    witnesses = []
    for p in primes_through(99999):
        if not pending:
            break
        if p <= 3 or p % 4 != 3:
            continue
        modulus = p*p
        values = [(-1-pow(d << 44, L, modulus)) % modulus for d in pending]
        counts = Counter(v % p for v in values)
        base = min(counts, key=lambda item: (-counts[item], item))
        lifts = Counter(v//p for v in values if v % p == base)
        lift = min(range(p), key=lambda j: (lifts[j], j))
        delta = base+p*lift
        constraints.append((p, delta))
        keep = []
        for d, v in zip(pending, values):
            if v % p == base and v != delta:
                witnesses.append((d, p))
            else:
                keep.append(d)
        pending = keep
    assert not pending
    print("Fresh inert primes and last p", len(constraints)-5, constraints[-1][0])
    lower = ((xs[0]*ys[0])**1024).bit_length()-1
    initial = prod(p*p for p, _ in constraints)
    assert lower*(L//1024)-24-257-initial.bit_length() == 147638823
    endpoint(xs[0]*ys[0], 332192874, 100000020)
    endpoint(xs[-1]*ys[-1], 333192697, 100300997)
    wheel = [(p, 0) for p in progression_primes(2*L, 1 << 32)]
    assert len(wheel) == 44
    for guards in (constraints, constraints+wheel):
        shifts(guards, witnesses)


def shifts(constraints, witnesses):
    modulus = prod(p*p for p, _ in constraints)
    width = 332192873-44*L
    bits = width-24-257-modulus.bit_length()
    assert bits >= 147638000 and modulus.bit_length() <= 100000
    power = 44*L+24+bits
    t = 0
    for p, delta in constraints:
        q = p*p
        rest = modulus//q
        t += rest*(delta*pow(rest*pow(2, power, q), -1, q) % q)
    t %= modulus
    if t % 2 == 0:
        t += modulus
    for multiplier in (t, t-2*modulus):
        assert multiplier % 2 == 1 and abs(multiplier) < 2*modulus
        assert all((multiplier*pow(2, power, p*p)-delta) % (p*p) == 0
                   for p, delta in constraints)
        for d, p in witnesses:
            value = (1+pow(d << 44, L, p*p)+multiplier*pow(2, power, p*p)) % (p*p)
            assert value > 0 and value % p == 0
    print("Total guards, modulus bits, width, normalized valuation",
          len(constraints), modulus.bit_length(), width, bits)
    print("Odd multiplier residues modulo 10^12", t % 10**12, (t-2*modulus) % 10**12)


def physical():
    xs = [p for p in primes_through(444557) if p >= 409237]
    ys = [y for y in range(96509, 104804) if gcd(y, 6) == 1]
    assert len(xs) == len(ys) == 2766
    assert 2**35 < xs[0]*ys[0] < xs[-1]*ys[-1] < 2**36
    assert 2 << 35 < 2*xs[0]*ys[0] < 2*xs[-1]*ys[-1] < 3 << 35
    assert xs[-1]*ys[-1]-xs[0]*ys[0] < 1 << 33
    print("Surviving normalized collision", collision(xs, set(ys)))
    projections = set()
    for axis in (xs, ys):
        largest, witness = maximum(axis, 1 << 18)
        full, first, low_order = axis_terms(axis, L, 1 << 18)
        frequencies = Counter(normalized(d, 7) for d in axis)
        assert len(frequencies) == 128
        logs = [log_five(d, BITS) for d in axis]
        assert len(set(logs)) == len(axis)
        assert order(logs, 1 << 18) == full
        print("Max, witness size and initial values, full, first, restricted, min class",
              largest, len(witness), witness[:8], full, first, low_order, min(frequencies.values()))
        projections.update(normalized(d, 9) for d in axis[:3])
    checks = 0
    for x, y in product(xs[::139], ys[::151]):
        idx = (log_five(x, BITS)+log_five(y, BITS)) % (1 << BITS)
        assert log_five(x*y, BITS) == idx
        modulus = 1 << (BITS+2)
        residue = pow(5, idx, modulus)
        d = modulus+min(residue, modulus-residue)
        assert d == x*y and normalized(residue, BITS) == normalized(d, BITS)
        checks += 1
    print("Signed product controls, high cut", checks, 35*(L-1)-1)
    assert gaussian(512, projections) == 128
    print("At precision 2^33, selected residue pairs and axis rank", len(projections)**2, 128)
    alias(xs, ys)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    toy_products((11, 13, 17, 19), (3, 5, 7, 9), 64)
    toy_products((23, 29, 31, 37), (5, 7, 11, 13), 256)
    for n in (2, 4, 8, 16, 32):
        total, rank = expanded_ranks(n)
        assert gaussian(n, range(n)) == rank
        print("Scaled length, expanded binary rank and ring rank", n, total, rank)
    physical()
