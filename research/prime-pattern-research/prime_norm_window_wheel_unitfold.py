"""Two-coordinate Fermat-like squares with a distributed quadratic unit."""

from collections import Counter
from itertools import product
from math import gcd, prod
from random import Random

from prime_norm_window_wheel_mixedsign import prime
from prime_norm_window_wheel_narrowfold import R, exact_root, lift, old
from prime_norm_window_wheel_randomcarry import cycle


N = 3 << 20
ORDER = 15 << 33
ZERO = (0, 0)
ONE = (1, 0)
THETA = (0, 1)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(x, s):
    return x[0]*s, x[1]*s


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+b*d, a*d+b*c+b*d


def unit(k):
    value = ONE
    power = THETA if k >= 0 else (-1, 1)
    k = abs(k)
    while k:
        if k & 1:
            value = mul(value, power)
        power = mul(power, power)
        k //= 2
    return value


def norm(x):
    a, b = x
    return a*a+a*b-b*b


def generator(r, k):
    return add((1 << r, 0), unit(k))


def lucas(k):
    a, b = unit(k)
    return 2*a+b


def reduce_pair(x, generator):
    a, b = generator
    size = norm(generator)
    numerator = mul(x, (a+b, -b))
    quotient = tuple((v+size//2)//size for v in numerator)
    return add(x, scale(mul(generator, quotient), -1))


def quotient_power(base, exponent, ideal):
    # Repeated binary powers in a fundamental parallelogram of the ideal.
    x = ONE
    z = (base, 0)
    while exponent:
        if exponent & 1:
            x = reduce_pair(mul(x, z), ideal)
        z = reduce_pair(mul(z, z), ideal)
        exponent //= 2
    return x


def labels():
    stats = Counter()
    examples = {}
    for r in range(5, 41):
        for k in range(2, r+1, 2):
            if k % 12 not in (2, 10):
                continue
            ideal = generator(r, k)
            size = norm(ideal)
            level = 1 << r
            u = lucas(k)
            assert u % 6 == 3 and size % 24 == 17
            assert size == level*level+u*level+1
            assert (size % 5 == 0) == (r % 4 == 0)
            g = gcd(*ideal)
            assert g == gcd(level-1, unit(k//2)[1])*gcd(level+1, lucas(k//2))
            assert size % (g*g) == 0
            if g > 1:
                assert reduce_pair((size//g, 0), ideal) == ZERO
                stats["content"] += 1
                examples.setdefault("content", (r, k, size, g))
            if any(v % size for v in ideal):
                assert reduce_pair(ideal, ideal) == ZERO
                stats["component failures"] += 1
            factor = gcd(r, k//2)
            if factor > 1:
                part = norm(generator(r//factor, k//factor))
                assert 1 < part < size and size % part == 0
                stats["odd gcd"] += 1
            if r > 14:
                continue
            label = prime(size)
            stats["labels"] += 1
            stats["prime"] += label
            for base in (3, 6):
                v = quotient_power(base, (size-1)//2, ideal)
                ordinary = pow(base, (size-1)//2, size)
                assert reduce_pair((ordinary, 0), ideal) == v
                assert (v == (-1, 0)) == (ordinary == size-1) == label
    print("ideal and labels", dict(stats), examples)


def shape(n, r, k):
    e = [(r*i+n-1)//n for i in range(2*n+1)]
    f = [(k*i+n-1)//n for i in range(2*n+1)]
    return e, f


def read(digits, top, e, f):
    value = scale(top, -1)
    for i, x in enumerate(digits):
        value = add(value, scale(mul(x, unit(-f[i])), 1 << e[i]))
    return value


def direct(digits, e, f, diagonal=False, fault=None):
    n = len(digits)
    out = [ZERO]*n
    for i, x in enumerate(digits):
        for j in (range(i, i+1) if diagonal else range(n)):
            z = mul(x, digits[j])
            index = i+j
            if f[i]+f[j] > f[index]:
                z = mul(z, THETA if fault == "direction" else (-1, 1))
            weight = 1 << (e[i]+e[j]-e[index])
            if index >= n and fault != "wrap":
                weight = -weight
            out[index % n] = add(out[index % n], scale(z, weight))
    return out


def correct(coeffs, digits, top):
    out = [add(a, scale(mul(x, top), -2)) for a, x in zip(coeffs, digits)]
    out[0] = add(out[0], mul(top, top))
    return out


def scan(values, e, f, carry=ZERO):
    out = []
    for i, x in enumerate(values):
        radix = 1 << (e[i+1]-e[i])
        y = add(x, carry)
        high = tuple((v+radix//2)//radix for v in y)
        out.append(add(y, scale(high, -radix)))
        carry = mul(high, THETA) if f[i+1] != f[i] else high
    return out, carry


def normalize(values, e, f):
    out, top = scan(values, e, f)
    out, top = scan(out, e, f, scale(top, -1))
    assert max(map(abs, top)) <= 1
    return out, top


def channels(order=ORDER, factors=(2, 3, 5)):
    fields = []
    start = 2**64//order
    for j in range(start, start-4096, -1):
        p = j*order-1
        if pow(2, p-1, p) != 1:
            continue
        root = exact_root(p, order, factors)
        assert (2**33-1)**2 > p
        delta = pow(5, (p+1)//4, p)
        roots = [(1+sign*delta)*pow(2, -1, p) % p for sign in (-1, 1)]
        assert len(set(roots)) == 2 and all((t*t-t-1) % p == 0 for t in roots)
        fields.append((p, root, roots))
        if len(fields) == 2:
            return fields
    raise AssertionError("field search exhausted")


def twist(n, r, k, p, root, t, order=ORDER):
    assert order % (2*n) == 0 and gcd(n, (p-1)//2) == 1
    eta = old.power(root, order//(2*n), p)
    assert old.power(eta, n, p) == (p-1, 0)
    square = pow(t, k, p)*pow(2, -r, p) % p
    h = old.mul(eta, (pow(square, pow(n, -1, (p-1)//2), p), 0), p)
    assert old.power(h, n, p) == (-square % p, 0)
    return h, old.mul(eta, eta, p)


def transform(digits, e, f, field):
    p, root, roots = field
    n = len(digits)
    rows = []
    for t in roots:
        h, zeta = twist(n, e[n], f[n], p, root, t)
        powers = [old.power(zeta, j, p) for j in range(n)]
        weights = [old.mul((pow(2, e[j], p)*pow(t, -f[j], p) % p, 0),
                           old.power(h, j, p), p) for j in range(n)]
        data = [old.mul(weights[j], ((x+t*y) % p, 0), p)
                for j, (x, y) in enumerate(digits)]
        spec = [old.dot((powers[j*i % n] for j in range(n)), data, p) for i in range(n)]
        assert all(spec[-1-i] == (x, -y % p) for i, (x, y) in enumerate(spec))
        sq = [old.mul(z, z, p) for z in spec]
        values = []
        for i, weight in enumerate(weights):
            v = old.dot((powers[-j*i % n] for j in range(n)), sq, p)
            a, b = old.mul(v, old.power(weight, p*p-2, p), p)
            assert b == 0
            values.append(a*pow(n, -1, p) % p)
        rows.append(values)
    t, s = roots
    high = [(x-y)*pow(t-s, -1, p) % p for x, y in zip(*rows)]
    return [(x-t*y) % p for x, y in zip(rows[0], high)]+high


def flat(values):
    return [a for a, _ in values]+[b for _, b in values]


def endpoint(digits, top):
    return (add(digits[0], scale(top, -1)) == (-1, 0)
            and all(x == ZERO for x in digits[1:]))


def stress(n, e, f, ideal, halves, stats):
    for top in product((-1, 0, 1), repeat=2):
        digits = [add((-1, 0), top)]+[ZERO]*(n-1)
        assert endpoint(digits, top)
        assert read(digits, top, e, f) == (-1, 0)
        stats["positive codes"] += 1
        for i, delta in product(range(n), (ONE, THETA)):
            changed = digits.copy()
            changed[i] = add(changed[i], delta)
            assert not endpoint(changed, top)
            assert reduce_pair(add(read(changed, top, e, f), ONE), ideal) != ZERO
            stats["negative codes"] += 1
        if top == ZERO:
            continue
        edges = [tuple(-b if t > 0 else b-1 if t < 0 else 0 for t in top)
                 for b in halves]
        values = edges.copy()
        values[-1] = add(values[-1], scale(top, 2*halves[-1]))
        assert scan(values, e, f) == (edges, top)
        out, q = normalize(values, e, f)
        assert reduce_pair(add(read(out, q, e, f),
                               scale(read(values, ZERO, e, f), -1)), ideal) == ZERO
        stats["injections"] += 1
        stats["retained"] += q != ZERO


def grid(fields):
    rng = Random(20261220348)
    stats = Counter()
    primes = [p for p, _, _ in fields]
    for n in (4, 6, 8, 12, 16):
        for r, k in product((12*n, 12*n+1, 13*n-1), range(2, n, 2)):
            e, f = shape(n, r, k)
            ideal = generator(r, k)
            halves = [1 << (e[j+1]-e[j]-1) for j in range(n)]
            stress(n, e, f, ideal, halves, stats)
            for mode in range(3):
                if mode == 2:
                    digits = [(rng.randrange(-b, b), rng.randrange(-b, b)) for b in halves]
                else:
                    digits = [(-b, -b) if mode == 0 else (b-1, -b) for b in halves]
                top = ((mode+1) % 3-1, (mode+2) % 3-1)
                x = read(digits, top, e, f)
                coeff = direct(digits, e, f)
                diag = [v % 2 for v in flat(direct(digits, e, f, diagonal=True))]
                assert max(map(abs, flat(coeff))) <= 3*cycle(n, 2*r)
                residues = [transform(digits, e, f, field) for field in fields]
                assert lift(residues, primes, diag) == flat(coeff)
                stats["odd parity"] += sum(diag)
                stats["coefficients"] += 2*n
                stats["channels"] += 4
                for fault in ("direction", "wrap"):
                    stats[fault] += direct(digits, e, f, fault=fault) != coeff
                stats["top"] += reduce_pair(add(read(coeff, ZERO, e, f),
                                                scale(mul(x, x), -1)), ideal) != ZERO
                for scale_by in (1, 3, 6):
                    adjusted = [scale(z, scale_by) for z in correct(coeff, digits, top)]
                    out, carry = normalize(adjusted, e, f)
                    assert reduce_pair(add(read(out, carry, e, f),
                                           scale(mul(x, x), -scale_by)), ideal) == ZERO
                    stats["steps"] += 1
                    stats["nonzero final tops"] += carry != ZERO
    print("grid", dict(stats))


def powers():
    stats = Counter()
    for n, k in ((4, 2), (12, 10)):
        positive = []
        for r in range(4*n, 12*n):
            size = norm(generator(r, k))
            if pow(3, (size-1)//2, size) == size-1:
                positive.append(r)
        print("additional positive exponents", k, positive)
        for r, base in product([12*n, 12*n+1, 13*n-1]+positive, (3, 6)):
            e, f = shape(n, r, k)
            gen = generator(r, k)
            size = norm(gen)
            digits = [(base, 0)]+[ZERO]*(n-1)
            top = ZERO
            for bit in bin((size-1)//2)[3:]:
                raw = correct(direct(digits, e, f), digits, top)
                if bit == "1":
                    raw = [scale(z, base) for z in raw]
                digits, top = normalize(raw, e, f)
                stats["steps"] += 1
            done = endpoint(digits, top)
            answer = pow(base, (size-1)//2, size)
            assert reduce_pair(read(digits, top, e, f), gen) == reduce_pair((answer, 0), gen)
            assert done == (answer == size-1)
            stats["powers"] += 1
            stats["passed"] += done
    print("complete", dict(stats))


def supply(first, end, maximum):
    raw = filtered = after_five = 0
    for k in range(2, maximum+1, 2):
        if k % 12 not in (2, 10):
            continue
        raw += end-first
        after_five += end-first-((end-1)//4-(first-1)//4)
        period = 4*(k//2)
        good = [j % 4 != 0 and gcd(j, k//2) == 1 for j in range(period)]
        full, tail = divmod(end-first, period)
        filtered += full*sum(good)+sum(good[j % period] for j in range(first, first+tail))
    return raw, after_five, filtered


def physical(fields):
    primes = [p for p, _, _ in fields]
    capacity = prod(primes)
    lo, hi = R-1, R+(1 << 22)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if 3*cycle(N, 2*mid) < capacity:
            lo = mid
        else:
            hi = mid
    assert lo >= R and 3*cycle(N, 2*lo) < capacity <= 3*cycle(N, 2*hi)
    assert 6*(2**128+2**55)+2**80+2**52 < 2**131
    assert R//N == lo//N == 52
    for p, root, roots in fields:
        for t, r, k in product(roots, (R, lo), (2, 2990, 4094)):
            twist(N, r, k, p, root, t)
    print("fields, cap ratio at start, final r", primes, 3*cycle(N, 2*R)/capacity, lo)
    wide = 101 << 15
    common = channels(101*ORDER, (2, 3, 5, 101))
    capacity2 = prod(p for p, _, _ in common)
    for width in (N, wide):
        print("common fields, words, final ratio", [p for p, _, _ in common],
              2*width, 3*cycle(width, 2*lo)/capacity2)
        for (p, root, roots), r, k in product(common, (R, lo), (2, 2990, 4094)):
            for t in roots:
                twist(width, r, k, p, root, t, 101*ORDER)
    assert 3*cycle(wide, 2*lo) < capacity2
    assert R//wide == lo//wide == 50
    assert 2*(6*(2**128+2**55)+2**82+2**52) < 2**(50+82)
    print("slots raw, after five, after gcd", supply(R, hi, 4096))
    print("V2990 bits, popcount", lucas(2990).bit_length(), lucas(2990).bit_count())


if __name__ == "__main__":
    fields = channels()
    labels()
    grid(fields)
    powers()
    physical(fields)
