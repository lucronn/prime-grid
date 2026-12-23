"""A universal half-table for the terminal Jacobi functional at any cubic level."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import isqrt, prod

from flint import ctx, fmpz

from quadratic_line_middle import divisors
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_cubic_tree import CubicField, sections
from quadratic_line_radius_newton import GF4, PHASE
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import first_power
from quadratic_line_radius_wheel_norm import Row, bit, sample
from quadratic_line_radius_wheel_trace import split_primes, toy_conductor


HEIGHTS = (1, 3, 9, 27, 81)


def power(index):
    return PHASE[index % 3]


def nonresidue(value, p):
    return int(pow(value, (p-1)//2, p) == p-1)


@cache
def cycle(p, step):
    """Affine recurrence once around the cycle. Slot zero stores its correction."""
    current = 0
    values = []
    for i in range(p):
        values.append(current)
        current = GF4[3][current ^ nonresidue(step*i, p)]
    values[0] = GF4[power(-p)][current]
    return values


def full_lookup(p, h, value):
    step = 8*h % p
    values = cycle(p, step)
    i = value*pow(step, -1, p) % p
    if not i:
        return values[0]
    return values[i] ^ GF4[power(-i)][values[0]]


def correction(p, s):
    return int((s+p) % 3 == 0)


def origin(p):
    return int(p % 8 == 7 and p % 3 == 2)


@cache
def half_cycle(p):
    """Set the unknown bit b(1) to zero, then solve the reflected boundary."""
    n = (p-1)//2
    previous, current = origin(p), 0
    values = []
    for s in range(1, n+1):
        values.append(current)
        previous, current = current, nonresidue(s, p) ^ previous ^ current
    values[0] = previous ^ current ^ ((p % 8 == 7)*correction(p, n))
    return values


def half_bit(p, s, nonsquare, reflect=True):
    if not s:
        return origin(p)
    i = min(s, p-s)
    values = half_cycle(p)
    value = values[i-1] if i > 1 else 0
    if i % 3:
        value ^= values[0]
    flip = reflect and i != s and p % 8 == 7
    return value ^ ((nonsquare ^ flip)*correction(p, s))


def half_lookup(p, h, value, reflect=True, scale=True):
    step = 8*h % p
    s = value*pow(step, -1, p) % p
    nonsquare = scale and nonresidue(step, p)
    current = half_bit(p, s, nonsquare, reflect)
    previous = half_bit(p, (s-1) % p, nonsquare, reflect)
    return (previous ^ current) | (current << 1)


def table_checks():
    stats = Counter()
    for p in split_primes(127):
        local = [int(fmpz(i).jacobi(p) == -1) for i in range(p)]
        assert len(half_cycle(p)) == (p-1)//2
        stats["half bits"] += (p-1)//2
        for h in HEIGHTS:
            for v in range(p):
                full = full_lookup(p, h, v)
                shared = half_lookup(p, h, v)
                assert full == shared
                assert full ^ GF4[2][full_lookup(p, h, v+8*h)] == local[v]
                stats["omitted reflection"] += half_lookup(p, h, v, reflect=False) != full
                stats["omitted scaling"] += half_lookup(p, h, v, scale=False) != full
                for r in (1, 2):
                    direct = 0
                    for i in range(p):
                        direct ^= local[(v+8*h*i) % p]*power(r*i)
                    direct = GF4[power(r*p)][direct]
                    assert direct == (shared if r == 1 else GF4[shared][shared])
                    stats["wrong root"] += direct != shared
                    stats["local comparisons"] += 1
    for key in ("omitted reflection", "omitted scaling", "wrong root"):
        assert stats[key], key
    print("Period and half-period checks", dict(stats))


def endpoint(primes, h, value, r, lookup):
    result = 0
    for p in primes:
        result ^= lookup(p, h, value)
    return result if r == 1 else GF4[result][result]


def project(row, m, h):
    """Use the lower field's inverse digit and finite length."""
    remaining = h//m
    index = -row.lead*pow(row.increment, -1, remaining) % remaining
    start = row.start+row.step*index
    count = (row.length+remaining-1-index)//remaining
    phase = (row.lead+row.increment*index)//remaining
    return start, count, phase


def channels(primes, d, h, projection, lookup):
    start, count, phase = projection
    r = 8*d % 3
    left = endpoint(primes, h, start, r, lookup)
    right = endpoint(primes, h, start+8*h*count, r, lookup)
    tail = power(r*count)
    weighted = left ^ GF4[tail][right]
    plain = GF4[power(r)][1 ^ tail]
    scale = GF4[power(phase)]
    return scale[weighted], scale[plain], scale[left]


def literal(field, primes, row):
    weighted = plain = 0
    for j in range(row.length):
        term = field.phase(row.lead+row.increment*j)
        plain ^= term
        if bit(primes, row.start+row.step*j):
            weighted ^= term
    level = field.h
    while level > 1:
        weighted = sections(weighted)[0]
        plain = sections(plain)[0]
        level //= 3
    return weighted, plain


def finite_rows():
    stats = Counter()
    x = 2**17
    for modulus, d, t, h in product((7, 17, 119, 161), (7, 31, 41, 65), (1, 3), HEIGHTS):
        n = (x-1)**2-x*(modulus*t)**2
        if n <= 0:
            continue
        primes = tuple(int(p) for p, _ in fmpz(modulus).factor())
        assert selected(d) and d % 3
        lengths = [0, 1, 11, 2*h+1, 3*h+5]
        if h == 3:
            lengths += [6*modulus*h, 6*modulus*h+1]
        for length in lengths:
            original = Row(d % 8, 8, length, d*(d % 8)-n, 8*d)
            fixed = project(original, 1, h)
            coef = 1 ^ bit(primes, d)
            for m in HEIGHTS:
                if m > h:
                    break
                row = sample(original, m)
                result = project(row, m, h)
                assert result == fixed
                start, count, phase = result
                assert d*start-n == phase*h and row.step*(h//m) == 8*h
                expected = literal(CubicField(3*h//m), primes, row)
                weighted, plain, first = channels(primes, d, h, result, half_lookup)
                assert (weighted, plain) == expected
                assert channels(primes, d, h, result, full_lookup) == (weighted, plain, first)
                if length == 6*modulus*h:
                    assert not weighted and not plain
                    stats["period cancellations"] += 1
                combined = weighted ^ (coef*plain)
                stats["terminal omission"] += weighted != first
                stats["phase omission"] += combined != GF4[power(-phase)][combined]
                stats["unweighted omission"] += combined != weighted
                stats["empty"] += not count
                stats["multiple offsets"] += count > 1
                stats["finite traces"] += 1
    for key in ("period cancellations", "terminal omission", "phase omission",
                "unweighted omission", "empty", "multiple offsets"):
        assert stats[key], key
    print("Trace through intermediate levels", dict(stats))


def active_pairs(n, a, h):
    """Independent support oracle for the larger miniature boxes."""
    support = defaultdict(list)
    for k in range(-((n-1)//(8*h)), ((2 << (2*a))-1-n)//(8*h)+1):
        product_value = n+8*h*k
        for d in divisors(product_value):
            e = product_value//d
            if (in_box(d, e, a) and selected(d) and d % 8 in (1, 7)
                    and d % 8 == e % 8):
                support[d].append((e, k))
    return support


def miniature_label(n, a, h, primes, stats):
    support = active_pairs(n, a, h)
    if a == 9:
        rows = (d for d in range(7, 1 << (2*a), 2)
                if d % 3 and d % 8 in (1, 7) and selected(d))
    else:
        rows = support.keys()
    value = omitted = 0
    visited = set()
    modulus = prod(primes)
    for d in rows:
        x = d % 8
        length = len(range(x, 1 << (2*a+1-d.bit_length()), 8))
        original = Row(x, 8, length, d*x-n, 8*d)
        result = project(original, 1, h)
        start, count, phase = result
        entries = support.get(d, ())
        assert count == len(entries)
        stats["all-row visits" if a == 9 else "oracle visits"] += 1
        if not count:
            continue
        visited.add(d)
        m = 1
        while m <= h:
            assert project(sample(original, m), m, h) == result
            m *= 3
            stats["level agreements"] += 1
        weighted, plain, _ = channels(primes, d, h, result, half_lookup)
        assert (weighted, plain) == channels(primes, d, h, result, full_lookup)[:2]
        expected = cofactor = unit = 0
        for j, (e, k) in enumerate(entries):
            assert e == start+8*h*j and phase+8*d*j == 8*k
            chi = fmpz(e).jacobi(modulus)
            assert chi and fmpz(d).jacobi(modulus)*chi == (1 if k == 0 else -1)
            cofactor ^= (chi < 0)*power(8*k)
            unit ^= power(8*k)
            expected ^= int(k == 0)
            stats["nonzero offsets"] += k != 0
        assert (cofactor, unit) == (weighted, plain)
        combined = weighted ^ ((1 ^ bit(primes, d))*plain)
        assert combined == expected == int(n % d == 0)
        value ^= combined
        omitted ^= weighted
        stats["occupied rows"] += 1
    assert visited == set(support)
    answer = len(divisors(n))//2 % 2
    assert value == answer
    stats["labels"] += 1
    stats["missing side"] += omitted != answer
    return value, omitted, answer


def miniature():
    decoder = Decoder(17)
    omega = decoder.field.generator(3)
    stats = Counter()
    for a in range(9, 30, 2):
        x = 2**a
        h = first_power(x*x)//9
        modulus = toy_conductor(a, 8*h)
        if not modulus:
            continue
        primes = tuple(int(p) for p, _ in fmpz(modulus).factor())
        for u in (1, 3, 5):
            slopes = range(1, min(33, isqrt(x-2)//(modulus*u))+1, 2)
            if not slopes:
                continue
            actual = control = wanted = 0
            for j, t in enumerate(slopes):
                n = (x-1)**2-x*(modulus*u*t)**2
                value, wrong, answer = miniature_label(n, a, h, primes, stats)
                tag = decoder.tags[j]
                upper = decoder.field.mul(tag, omega)
                basis = (0, tag, upper, tag ^ upper)
                actual ^= basis[value]
                control ^= basis[wrong]
                wanted ^= answer*tag
            assert wanted == actual
            stats["words"] += 1
            stats["missing side words"] += wanted != control
    assert stats["labels"] == 177 and stats["words"] == 25
    assert stats["nonzero offsets"] and stats["missing side words"] and stats["all-row visits"]
    print("Tagged miniature boxes", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    table_checks()
    finite_rows()
    miniature()
