"""Two-step norms, numerator transitions and finite Jacobi endpoint checks."""

from collections import Counter
from dataclasses import dataclass
from functools import cache
from itertools import product
from math import gcd, prod

from flint import ctx

from primitive import divide, multiply
from quadratic_line_radius_cubic_tree import CubicField, descend, sections
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_wheel_trace import endpoint_fractions, quotient
from smooth import row_rank


PRIMES = ((7,), (17,), (23,), (7, 17), (7, 23))


@cache
def squares(p):
    return {j*j % p for j in range(p)}


@cache
def bit(primes, x):
    return sum(x % p not in squares(p) for p in primes) % 2


def split(poly, modulus):
    parts = [0]*modulus
    while poly:
        term = poly & -poly
        j, i = divmod(term.bit_length()-1, modulus)
        parts[i] |= 1 << j
        poly ^= term
    return parts


def dilate(poly, modulus):
    return sum(1 << (modulus*i) for i in range(poly.bit_length()) if poly >> i & 1)


def norm_partner(den):
    """The two conjugates of D other than D itself, multiplied over F₂."""
    x, y, z = sections(den)
    a = multiply(x, x) ^ (multiply(y, z) << 1)
    b = multiply(x, y) ^ (multiply(z, z) << 1)
    c = multiply(x, z) ^ multiply(y, y)
    return dilate(a, 3) ^ (dilate(b, 3) << 1) ^ (dilate(c, 3) << 2)


def section_product(numerator, partner, modulus, digit):
    """Only the requested congruence of the product, including the carry."""
    left, right = split(numerator, modulus), split(partner, modulus)
    answer = 0
    for i in range(modulus):
        answer ^= multiply(left[i], right[(digit-i) % modulus]) << (i > digit)
    return answer


@cache
def canonical(primes, step):
    den, first, last = endpoint_fractions(primes, 0, step, 0)[1]
    assert first == last
    return den, first


@cache
def shift_poly(den, numerator, exponent):
    power = 2
    while exponent:
        if exponent & 1:
            numerator = divide(multiply(numerator, power), den)[1]
        exponent >>= 1
        if exponent:
            power = divide(multiply(power, power), den)[1]
    return numerator


def shifted(primes, start, step):
    period = prod(primes)
    den, numerator = canonical(primes, step % period)
    index = (-start*pow(step, -1, period)) % period
    return den, shift_poly(den, numerator, index)


def formal_checks():
    stats = Counter()
    for primes, q in product(PRIMES, (8, 24)):
        period = prod(primes)
        den, initial = canonical(primes, q)
        degree = den.bit_length()-1
        middle, _ = canonical(primes, 3*q)
        assert canonical(primes, 9*q) == (den, initial)
        assert (middle == den) == all(3 in squares(p) for p in primes)
        stats["fixed norms"] += middle == den
        stats["exchanged norms"] += middle != den
        first = norm_partner(den)
        both = multiply(first, dilate(norm_partner(middle), 3))
        for modulus, partner in ((3, first), (9, both)):
            new_den, new_initial = canonical(primes, modulus*q)
            assert multiply(den, partner) == dilate(new_den, modulus)
            inv = pow(modulus, -1, period)
            for digit in range(modulus):
                images = []
                for j in range(degree):
                    raw = section_product(1 << j, partner, modulus, digit)
                    assert raw == split(partner << j, modulus)[digit]
                    images.append(raw)
                    b = shift_poly(den, initial, j)
                    transformed = section_product(b, partner, modulus, digit)
                    expected = shift_poly(new_den, new_initial, (j-digit)*inv % period)
                    assert transformed == expected
                    stats["basis images"] += 1
                    if modulus == 9 and not digit:
                        stats["false identity"] += transformed != b
                    if modulus == 9:
                        left = section_product(b, first, 3, digit % 3)
                        assert section_product(left, norm_partner(middle), 3,
                                               digit//3) == transformed
                assert row_rank(images) == degree
                stats["full rank maps"] += 1
        for x in range(period):
            gcd_den, oracle, _ = endpoint_fractions(primes, x, q, 0)[1]
            assert shifted(primes, x, q) == (gcd_den, oracle)
            assert gcd_den == den
            following = (oracle ^ bit(primes, x)*den) >> 1
            assert following == shifted(primes, x+q, q)[1]
            wrong = sum(x % p == 0 or x % p not in squares(p) for p in primes) % 2
            stats["wrong local zero"] += wrong != (oracle & 1)
            for j in range(degree):
                prefix = suffix = 0
                for k in range(degree+1):
                    if den >> k & 1:
                        term = bit(primes, x+q*(j-k))
                        if k <= j:
                            prefix ^= term
                        else:
                            suffix ^= term
                assert prefix == suffix == (oracle >> j & 1)
                stats["coefficient pairs"] += 1
            stats["endpoint shifts"] += 1
    assert stats["false identity"] and stats["wrong local zero"]
    print("Formal norms and numerators", dict(stats))


@dataclass(frozen=True)
class Row:
    start: int
    step: int
    length: int
    lead: int
    increment: int


def sample(row, modulus):
    common = gcd(row.increment, modulus)
    if row.lead % common:
        return None
    stride = modulus//common
    inc = row.increment//common
    digit = -(row.lead//common)*pow(inc, -1, stride) % stride
    tail = (digit-row.length) % stride
    return Row(row.start+row.step*digit, row.step*stride,
               (row.length+tail-digit)//stride,
               (row.lead+row.increment*digit)//modulus, inc)


def evaluate(field, poly, exponent):
    value = 0
    while poly:
        term = poly & -poly
        value ^= field.phase((term.bit_length()-1)*exponent)
        poly ^= term
    return value


def derivative_one(poly):
    return sum(poly >> j & 1 for j in range(1, poly.bit_length(), 2)) % 2


def literal(field, primes, row, modulus=1):
    answer = 0
    for j in range(row.length):
        exponent = row.lead+row.increment*j
        if exponent % modulus == 0 and bit(primes, row.start+row.step*j):
            answer ^= field.phase(exponent//modulus)
    return answer


def node(field, primes, row, stats):
    den, left = shifted(primes, row.start, row.step)
    right = shifted(primes, row.start+row.step*row.length, row.step)[1]
    numerator = left ^ (right << row.length)
    polynomial = quotient(numerator, den)
    expected = sum(bit(primes, row.start+row.step*j) << j for j in range(row.length))
    assert polynomial == expected
    top = evaluate(field, numerator, row.increment)
    bottom = evaluate(field, den, row.increment)
    if not bottom:
        assert not top and field.phase(row.increment) == 1
        assert derivative_one(den) == 1
        top, bottom = derivative_one(numerator), 1
        stats["removable poles"] += 1
        stats["dropping pole"] += bool(top)
    else:
        wrong = evaluate(field, left ^ (left << row.length), row.increment)
        stats["same endpoint misses"] += wrong != top
    if field.conductor > 3 and row.increment % 3:
        partner = norm_partner(den)
        digit = -row.lead*pow(row.increment, -1, 3) % 3
        child = sample(row, 3)
        for value, offset, x in ((left, digit, child.start),
                                 (right, (digit-row.length) % 3,
                                  child.start+child.step*child.length)):
            traced = section_product(value, partner, 3, offset)
            assert traced == shifted(primes, x, child.step)[1]
            stats["sampled endpoints"] += 1
    return field.mul(field.phase(row.lead), top), bottom


def tower(fields, primes, original, stats):
    values = []
    previous = None
    for level in reversed(range(len(fields))):
        field = fields[level]
        modulus = fields[-1].conductor//field.conductor
        row = sample(original, modulus)
        direct = literal(field, primes, original, modulus)
        if row is None:
            assert not direct and (not previous or not previous[0])
            values.append(0)
            stats["dead rows"] += 1
            continue
        numerator, den = node(field, primes, row, stats)
        value = field.mul(numerator, field.inverse(den))
        assert value == direct
        if previous:
            top, bottom, common = previous
            assert bottom == field.power(den, common)
            assert top == field.mul(value, bottom)
            assert value == sections(values[-1])[0]
            stats["adjugates"] += 1
            stats["cube denominators"] += common == 3
        values.append(value)
        if level:
            common = gcd(3, row.increment)
            previous = (*descend(fields[level-1], numerator, den), common)
            assert sample(row, 3) == sample(original, 3*modulus)
        stride = row.step//original.step
        wrong_start = Row(original.start, row.step, row.length, row.lead, row.increment)
        floor_length = Row(row.start, row.step, original.length//stride, row.lead, row.increment)
        stats["wrong inverse misses"] += literal(field, primes, wrong_start) != value
        stats["floor misses"] += literal(field, primes, floor_length) != value
        if modulus == 3 and original.increment % 3 == 0:
            wrong = Row(row.start, row.step*3, row.length, row.lead, row.increment)
            stats["wrong nonunit misses"] += literal(field, primes, wrong) != value
        stats["empty lists"] += not row.length
        stats["rational nodes"] += 1
    return values


def field_checks():
    stats = Counter()
    fields = [CubicField(3**i) for i in range(1, 6)]
    x = 2**17
    for primes, d, length, t in product(PRIMES, (7, 31, 41, 65), (11, 39), (1, 3)):
        label = (x-1)**2-x*(prod(primes)*t)**2
        if label <= 0:
            continue
        assert selected(d) and d % 3 and label % 3
        start = d % 8
        unsplit = Row(start, 8, length, d*start-label, 8*d)
        good = (label-d*start)*pow(8*d, -1, 3) % 3
        for height in range(1, len(fields)+1):
            whole = tower(fields[:height], primes, unsplit, stats)
            joined = 0
            for i in range(3):
                begin = start+8*i
                split_row = Row(begin, 24, len(range(i, length, 3)), d*begin-label, 24*d)
                part = tower(fields[:height], primes, split_row, stats)
                joined ^= part[0]
                if i == good:
                    assert begin % 3 and part[1:] == whole[1:]
                    if height > 1:
                        assert sample(split_row, 3) == sample(unsplit, 3)
                else:
                    assert not any(part[1:])
            assert joined == whole[0]
            stats["subdivision checks"] += 1
    for key in ("dropping pole", "same endpoint misses", "wrong inverse misses",
                "wrong nonunit misses", "floor misses", "empty lists", "cube denominators"):
        assert stats[key], key
    print("Finite field descents", dict(stats))


if __name__ == "__main__":
    ctx.threads = 1
    formal_checks()
    field_checks()
