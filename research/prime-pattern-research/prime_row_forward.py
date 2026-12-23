"""Independent finite-prefix checks of the three forward row calculations."""

from collections import Counter
from functools import reduce
from math import gcd, isqrt
from operator import xor

from prime_cache_edges import actual_points
from prime_cache_rank import binary_rank
from prime_moment_row import check_polynomial, evaluate, monomial
from primitive import divide, divisors, multiply
from quadratic_line_radius_strip_primitive_hecke import euler_product
from reciprocal_check import complexity
from theta_decode import Field, poly_gcd, powers


def indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length()-1
        bits ^= low


def norm_bits(limit):
    bits = 0
    cap = 24*limit+7
    for x in range(1, isqrt(cap//4)+1, 2):
        for y in range(1, isqrt((cap-4*x*x)//3)+1, 2):
            n = 4*x*x+3*y*y
            if n % 24 == 7:
                bits ^= 1 << ((n-7)//24)
    return bits


def overlap(limit, lag):
    """Enumerate only signed divisors of twice the offset."""
    pairs = 0
    for z in divisors(2*lag):
        for diff in (z, -z):
            total, rem = divmod(2*lag//diff+1, 3)
            if rem or (total+diff) % 2:
                continue
            v = (total+diff)//2
            pairs += v*(3*v-1)//2 <= limit
    return pairs


def section(bits, residue, step):
    return sum(1 << (n//step) for n in indices(bits) if n % step == residue)


def euler_checks(limit, step, length, stats):
    mask = (1 << (limit+1))-1
    euler = 1
    for j in range(1, limit+1):
        euler ^= (euler << j) & mask
    assert euler == euler_product(limit, (1,))
    seventh = euler_product(limit, (1, 2, 4))
    assert seventh == norm_bits(limit)
    eighth = euler_product(limit, (8,))
    assert multiply(seventh, euler) & mask == eighth
    for lag in (1, 2, step, 2*step, 7*step):
        assert overlap(limit, lag) == (euler & (euler << lag)).bit_count()
        stats["overlaps"] += 1
    for bits, lag, scale in ((euler, step, 1), (eighth, length*step, 8)):
        union = (bits | (bits << lag)) & mask
        double = overlap(limit//scale, lag//scale)
        translated = ((bits << lag) & mask).bit_count()
        assert union.bit_count() == bits.bit_count()+translated-double
        stats["stencil" if scale == 1 else "injections"] += union.bit_count()-(scale == 1)

    residue = limit % step
    for b in (2, 4, 6):
        left = euler_product(limit, [1 << j for j in indices(b)])
        right = euler_product(limit, [1 << j for j in indices(7-b)])
        scale = b & -b
        inputs = []
        total = carries = 0
        for c in range(0, step, scale):
            u = section(left, c, step)
            v = section(right, (residue-c) % step, step)
            term = multiply(u, v) << (c > residue)
            assert term & ((1 << (limit//step+1))-1)
            total ^= term
            carries += c > residue
            inputs.append(u)
        assert carries == step//scale-1-residue//scale
        assert binary_rank(inputs)*16 >= len(inputs)
        assert (total ^ section(seventh, residue, step)) % (1 << (limit//step+1)) == 0
        stats["sectors"] += len(inputs)
        stats["carries"] += carries
    stats["prefix bits"] += limit+1
    return euler, seventh, eighth


def poly_weight(tape, weights):
    return reduce(xor, (v for v, bit in zip(weights, tape, strict=True) if bit), 0)


def boundary(tape, length, modulus, inv, endpoint, expected, stats):
    degree = modulus.bit_length()-1
    columns = []
    u = 0
    for i in range(degree):
        u = divide(multiply(inv, u), modulus)[1] ^ ((modulus >> i) & 1)
        columns.append(u)
    assert divide(multiply(inv, u), modulus)[1] == 1
    assert binary_rank(columns) == degree
    shifts = list(indices(modulus ^ 1))
    for seed in (0, (1 << degree)-1, 0x34DFEA179036AE0462 % (1 << degree)):
        c = [0]*length+[(seed >> i) & 1 for i in range(degree)]
        for j in reversed(range(length)):
            c[j] = tape[j] ^ reduce(xor, (c[j+i] for i in shifts))
        head = poly_weight(c[:degree], columns)
        tail = poly_weight(c[length:], columns)
        assert head ^ divide(multiply(tail, endpoint), modulus)[1] == expected
        stats["boundary states"] += 1
        stats["dropped tail errors"] += head != expected


def phase_fold(field, point, tape, length, order):
    c = [0]*(len(tape)+length+order)
    for j in reversed(range(len(tape))):
        c[j] = tape[j] ^ c[j+order]
    weights = powers(field, point, order)
    head = poly_weight(c[:order], weights)
    tail = poly_weight(c[length:length+order], weights)
    return head ^ field.mul(field.power(point, length), tail)


def rotate_inverse(planes, inv):
    """Multiply every packed coefficient by the inverse of T."""
    result = planes[1:]+[0]
    for bit in indices(inv):
        result[bit] ^= planes[0]
    return result


def cleared_section(limit, step, length, planes, inv, modulus, stats):
    # Use the full common dyadic divisor q=step. The remaining binomial
    # is active on this toy prefix, even though it is past the physical one.
    end, residue = divmod(limit, step)
    mask = (1 << (end+1))-1
    rhs = [0]*len(planes)
    base = euler_product(limit, [1 << j for j in indices(step+7)])
    selected = section(base, residue, step)
    v = 1
    for j in range(length+step):
        if (j < step) != (j >= length):
            for bit in indices(v):
                rhs[bit] ^= selected << j
        v = divide(multiply(v, inv), modulus)[1]
    low = [section(word, residue, step) for word in planes]
    shifted = low
    for _ in range(step):
        shifted = rotate_inverse(shifted, inv)
    euler = euler_product(end, (1,))
    for first, second, target in zip(low, shifted, rhs, strict=True):
        lhs = multiply(first ^ (second << step), euler)
        assert (lhs ^ target) & mask == 0
    stats["cleared coefficients"] += end+1


def geometric_checks(limit, step, length, pieces, field, modulus, stats):
    """One packed bit plane per binary coordinate of a coefficient."""
    euler, seventh, eighth = pieces
    mask = (1 << (limit+1))-1
    tape = [(seventh >> i) & 1 for i in range(limit, -1, -step)]
    labels = [24*(limit-j*step)+7 for j in reversed(range(length))]
    points = Counter(i for i, _, _ in actual_points(labels))
    direct = sum((points[i] & 1) << i for i in range(length))
    assert direct == sum(bit << i for i, bit in enumerate(reversed(tape[:length])))
    inv = monomial(field.order-1, modulus)
    weight = [1]
    for _ in range(length):
        weight.append(divide(multiply(inv, weight[-1]), modulus)[1])
    expected = poly_weight(tape[:length], weight[:-1])
    normalized = divide(expected << (length-1), modulus)[1]
    assert normalized == divide(direct, modulus)[1]
    stats["wrong orientation"] += normalized != expected
    boundary(tape, length, modulus, inv, weight[-1], expected, stats)

    planes = [0]*(modulus.bit_length()-1)
    for j, v in enumerate(weight[:-1]):
        for bit in indices(v):
            planes[bit] ^= (seventh << (step*j)) & mask
    assert sum(((v >> limit) & 1) << bit for bit, v in enumerate(planes)) == expected
    block_tape = []
    for j in range(0, length, 8):
        block = poly_weight(tape[j:j+8], weight[:8])
        block_tape.append(divide(multiply(block, weight[j]), modulus)[1])
    assert reduce(xor, block_tape) == expected
    stats["packed blocks"] += len(block_tape)
    cleared_section(limit, step, length, planes, inv, modulus, stats)
    rotated = rotate_inverse(planes, inv)
    for bit, (plain, shifted) in enumerate(zip(planes, rotated, strict=True)):
        inputs = (plain ^ (shifted << step)) & mask
        rhs = (eighth if bit == 0 else 0)
        rhs ^= (eighth << (step*length)) if (weight[-1] >> bit) & 1 else 0
        assert multiply(inputs, euler) & mask == rhs & mask
        ends = seventh if bit == 0 else 0
        ends ^= (seventh << (step*length)) if (weight[-1] >> bit) & 1 else 0
        assert inputs == ends & mask
    stats["packed coefficients"] += limit+1
    generator = field.generator()
    for j in (1, 3, 5):
        root = field.power(generator, j)
        assert evaluate(field, modulus, root) == 0
        phase = field.inverse(root)
        value = poly_weight(tape[:length], powers(field, phase, length))
        assert value == evaluate(field, expected, root)
        assert field.mul(value, field.power(root, length-1)) == evaluate(field, direct, root)
        if field.degree == 8:
            order = field.order//gcd(field.order, j)
            assert phase_fold(field, phase, tape, length, order) == value
            assert field.power(phase, order) ^ 1 == 0
            stats["scalar folds"] += 1
        stats["phases"] += 1
    if field.degree == 8:
        assert phase_fold(field, 1, tape, length, 1) == sum(tape[:length]) % 2
        stats["scalar folds"] += 1


def lambert_series(count, cap, field, delayed=True, origin=4735):
    result = [0]*count
    numerators = {}
    for d in range(1, cap+1):
        if gcd(d, 24) != 1:
            continue
        start = -origin*pow(24, -1, d) % d
        poly = []
        for i, tag in enumerate(powers(field, 2, 8)):
            lower = max(0, 1+(d*d-origin)//24-i) if delayed else 0
            first = lower+(start-i-lower) % d
            poly.extend([0]*max(0, first+1-len(poly)))
            poly[first] ^= tag
            for a in range(first, count, d):
                result[a] ^= tag
        numerators[d] = poly
    return result, numerators


def lambert_checks():
    field = Field(4)
    tags = powers(field, 2, 8)
    values, numerators = lambert_series(16, 72, field)
    early, _ = lambert_series(16, 72, field, False)
    stats = Counter()
    for a, value in enumerate(values):
        labels = [4735+24*(a+i) for i in range(8)]
        raw = Counter(i for i, _, _ in actual_points(labels))
        columns = []
        types = Counter()
        rows = Counter()
        for i, label in enumerate(labels):
            small = [d for d in divisors(label) if d*d < label]
            assert len(small) % 2 == raw[i] % 2
            columns.append(sum(1 << d for d in small))
            for d in small:
                rows[d] |= 1 << i
            if len(small) == 1:
                types[1] += 1
            elif len(small) == 2 and small[-1] < 8:
                types[small[-1]] += 1
        rank = binary_rank(columns)
        assert rank == len(labels)-sum(size-1 for size in types.values())
        if a == 0:
            assert columns[0] == columns[5] == (1 << 1)+(1 << 5)
        folded = 0
        for d, row in rows.items():
            start = -labels[0]*pow(24, -1, d) % d
            visits = 1+(7-start)//d
            assert row == sum(1 << (start+j*d) for j in range(visits))
            ratio = field.power(2, d)
            factor = field.mul(1 ^ field.power(ratio, visits), field.inverse(1 ^ ratio))
            folded ^= field.mul(tags[start], factor)
            stats["nonempty rays"] += 1
        assert value == folded == reduce(xor, (tags[i] for i, n in raw.items() if n % 2), 0)
        stats["rank deficits"] += 8-rank
        stats["undelayed errors"] += early[a] != value
        stats["labels"] += 8
    for d in (37, 41, 43, 47, 53, 59, 61, 67):
        assert poly_gcd(field, numerators[d], [1]*d) == [1]
        stats["pole sets"] += 1
    restricted, _ = lambert_series(256, 8, field)
    stats["restricted order"] = complexity(restricted)
    alternate, _ = lambert_series(16, 72, field, origin=4615)
    wrong, _ = lambert_series(16, 72, field, False, origin=4615)
    for a, value in enumerate(alternate):
        points = actual_points([4615+24*(a+i) for i in range(8)])
        assert value == reduce(xor, (tags[i] for i, _, _ in points), 0)
        stats["shifted errors"] += value != wrong[a]
    print("Lambert controls", dict(stats))
    assert stats["restricted order"] == 11 and alternate[0] != wrong[0]


def main():
    fields = [Field(8), Field(24)]
    moduli = [check_polynomial(f, f.generator()) for f in fields]
    assert moduli[-1] == 0x113B16DD4C65C9743F5
    stats = Counter()
    for step in (8, 16):
        for length in (8, 16, 24, 40, 80):
            limit = step*(510+length)+3
            pieces = euler_checks(limit, step, length, stats)
            for field, modulus in zip(fields, moduli, strict=True):
                geometric_checks(limit, step, length, pieces, field, modulus, stats)
    assert stats["wrong orientation"] and stats["dropped tail errors"]
    print("Euler controls", dict(stats))
    lambert_checks()


if __name__ == "__main__":
    main()
