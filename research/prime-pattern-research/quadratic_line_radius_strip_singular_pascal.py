"""Binary Pascal and odd-square controls for two-ended cubic contraction."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply
from quadratic_line_radius_strip_difference import pascal
from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_singular_section import parameters, polar


def dilate(bits, stride):
    return int(("0" * (stride-1)).join(bin(bits)[2:]), 2)


def section(bits, stride, residue):
    return int(bin(bits)[2:][::-1][residue::stride][::-1] or "0", 2)


def compose(bits, width):
    """Substitute 1+(1+x)^3 modulo x^width, for dyadic width."""
    mask = (1 << width)-1
    expanded = dilate(pascal(bits, width), 3)
    reduced = (expanded ^ (expanded >> width) ^ (expanded >> (2*width))) & mask
    return pascal(reduced, width)


def step(bits, degree, exponent, numerator, residue):
    width = 1 << degree.bit_length()
    mask = (1 << (degree+1))-1
    value = compose(bits, width)
    value = (value ^ (value << numerator)) & mask
    shifts = exponent % width
    while shifts:
        stride = shifts & -shifts
        value = (value ^ (value << stride) ^ (value << (2*stride))) & mask
        shifts -= stride
    return section(value, 3, residue)


def seeds(center, height, stats):
    modulus = 3**height
    L, M, _ = parameters(center, modulus)
    target = (L-13)//3
    slack = (center-modulus-13)//3
    b = (L-16)//24
    full = wrong = 1 | (1 << 4) | (1 << 8) | (1 << 12)
    compressed = 3
    for i in range(height-2):
        full = step(full, slack, -target-1, 2, target % 3)
        # Remove the numerator in the entire recurrence.
        width = 1 << slack.bit_length()
        wrong = step(wrong, slack, -target-1, width, target % 3)
        q = 1-i % 2
        next_b, residue = divmod(b-q, 3)
        assert residue == (slack//8) % 3
        compressed = step(compressed, slack//8, -b-1, 2-q, residue)
        b, target, slack = next_b, target//3, slack//3
        stripped = dilate(compressed, 8) << (slack % 8)
        p = 6 if q else 4
        rebuilt = multiply(stripped, 85 if p == 6 else 17)
        assert full == rebuilt & ((1 << (slack+1))-1)
        stats["edges"] += 1
    top = slack//8
    assert top == b-3*M//8 == 3*(center-modulus-13)//(8*modulus)
    mask = (1 << (top+1))-1

    def read(bits):
        packed = section(bits, 8, slack % 8) & mask
        return int(format(packed, "0%db" % (top+1))[::-1], 2)

    result = read(full ^ (full << 1))
    assert result == read(dilate(compressed, 8) << (slack % 8))
    stats["missing derivative"] += (result ^ read(wrong ^ (wrong << 1))).bit_count()
    stats["missing endpoint"] += (result ^ read(full)).bit_count()
    return result, top


def odd_square_seeds(center, height, top, marks):
    """Pair against the unnormalized theta series at stride 24*3^(height-2)."""
    modulus = 3**height
    R = modulus//9
    odd = range(1, isqrt((center-13)//modulus)+1, 2)
    row = 0
    for k in range(top+1):
        for t in odd:
            index = center-modulus*t*t-24*R*k
            if index >= 13:
                row ^= marks[index] << k

    # Coefficients of P(t^(1/3))^3 by two independent squares.
    cube = 0
    for u in range(1, isqrt(3*top)+1):
        for v in range(1, isqrt((3*top-u*u)//2)+1):
            if u % 3 and v % 3:
                cube ^= 1 << ((u*u+2*v*v)//3)
    mask = (1 << (top+1))-1
    value = 1
    result = 0
    for v in range(top+1):
        result |= ((value & row).bit_count() % 2) << v
        value = multiply(value, cube) & mask
    return result


def direct(bits, last):
    result = 0
    for j in range(last+1):
        k = j
        while True:
            result ^= ((bits >> (3*j+k)) & 1) << j
            if k == 0:
                break
            k = (k-1) & j
    return result


def split(bits, last):
    if not last:
        return bits & 1
    even = split(section(bits, 2, 0), last//2)
    odd = split(section((bits >> 3) ^ (bits >> 4), 2, 0), (last-1)//2)
    return dilate(even, 2) ^ (dilate(odd, 2) << 1)


def masked(bits, length, last):
    """One disjoint shear per binary place followed by a stride-three gather."""
    stride = 1
    while stride <= last:
        # For 0 <= h < stride choose the lower destination iff 3 | h+stride.
        low = sum(1 << h for h in range(-stride % 3, stride, 3))
        high = low ^ ((1 << stride)-1)
        block = low | (high << stride)
        padded = length + (-length) % (2*stride)
        repeat = ((1 << padded)-1)//((1 << (2*stride))-1)
        bits ^= (bits >> stride) & (block * repeat)
        stride *= 2
    return section(bits, 3, 0) & ((1 << (last+1))-1)


def miniature(heights, marks):
    stats = Counter()
    for s in heights:
        modulus = 3**s
        for center in range(1792, 25001, 2304):
            if center < modulus+13:
                continue
            allowed = (modulus//9)*(center & -center) > (center-modulus-13)//3
            control = stats if allowed else Counter()
            values, top = seeds(center, s, control)
            expected, _, last, _ = polar(center, s)
            answer = masked(values, top+1, last)
            if not allowed:
                stats["outside rows"] += 1
                stats["outside errors"] += (answer ^ expected).bit_count()
                continue
            assert answer == expected == direct(values, last) == split(values, last)
            assert values == odd_square_seeds(center, s, top, marks)
            assert (answer & 1) == sum(marks[center-modulus*t*t] for t in
                                       range(1, isqrt((center-5)//modulus)+1, 2)) % 2
            stats["rows"] += 1
            stats["odd rows"] += answer & 1
            stats["seeds"] += top+1
            stats["seed ones"] += values.bit_count()
            stats["outputs"] += last+1
            stats["ones"] += answer.bit_count()
    print(heights, dict(stats))


def holes(length):
    """Count powers of two and pairs of powers at even positive distance."""
    stop = length+2
    total = stop.bit_length()-2
    for gap in range(2, stop.bit_length(), 2):
        total += (stop//(1+(1 << gap))).bit_length()
    return total


def controls():
    rng = Random(194023)
    tested = ones = 0
    lengths = list(range(1, 258))
    lengths.extend((1 << k)+delta for k in range(9, 13) for delta in (-1, 0, 1))
    for length in lengths:
        last = (length-1)//3
        bits = rng.getrandbits(length)
        expected = direct(bits, last)
        assert split(bits, last) == masked(bits, length, last) == expected
        tested += last+1
        ones += expected.bit_count()
    print("arbitrary inputs, outputs, ones", len(lengths), tested, ones)
    reachable = [True]
    missing = 0
    for v in range(1, 65536):
        if v % 2:
            hit = v >= 3 and reachable[(v-3)//2]
        else:
            hit = reachable[v//2] or (v >= 4 and reachable[(v-4)//2])
        reachable.append(hit)
        n = v+3
        pair = n.bit_count() == 2 and n % 3 != 0
        assert hit == (n.bit_count() != 1 and not pair)
        missing += not hit
    assert missing == holes(len(reachable))
    print("unused through width", len(reachable), missing)


def production():
    n = 1 << 18
    for denominator in (16, 8):
        J = n*(n-1)//2 + 3**13//denominator
        length = 3*n*(n-1)//2 + 3**14//denominator + 1
        assert 3*J < length <= 3*J+3
        passes = J.bit_length()
        print("J, length, holes, bytes, passes, GiB",
              J, length, holes(length), (length+7)//8, passes,
              passes*length/2**33)
    r = 3**19
    t = 332_192_581
    assert r**3*(t+24) < 1 << (332_192_700-t)
    assert t < 2*r//3


if __name__ == "__main__":
    controls()
    _, marks = tables(25000)
    miniature((3, 5), marks)
    miniature((7, 9), marks)
    production()
