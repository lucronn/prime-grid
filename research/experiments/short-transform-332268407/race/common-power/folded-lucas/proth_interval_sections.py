"""Check mixed-radix coefficient extraction and shared section-shift bounds."""

from fractions import Fraction
from itertools import cycle
from math import comb, gcd, lcm, prod
from struct import iter_unpack

from flint import nmod_poly

from proth_binary_aligned import odd_lcm
from proth_binary_interval import COUNT, LIMIT, MARK, POWER, Q, RING, offset

LOWER = 332_192_815
WIDTH = 332_192_842


def first_crossing(y, count, schedule):
    modulus = 1
    steps = []
    for radix in cycle(schedule):
        modulus *= radix
        residue = y * (pow(3, y//2, modulus) + 1) % modulus
        reduced = modulus // gcd(modulus, residue)
        period = reduced // gcd(reduced, 6)
        steps.append((radix, residue // (modulus // radix)))
        if period >= count:
            assert reduced <= 18*count and y > reduced*(count + 1)*offset(count - 1)
            return steps, modulus, residue


def product_factor(coefficients, d, length, marker):
    """Multiply by the finite geometric series in marker*x^d, modulo Q²."""
    output = {}
    for i in range(length):
        scale = pow(marker, i, RING)
        for exponent, value in coefficients.items():
            key = exponent + i*d
            output[key] = (output.get(key, 0) + scale*value) % RING
    return {i: c for i, c in output.items() if c}


def literal_numerator(denominators, steps):
    """Section the joint numerator one digit at a time using polynomial arithmetic."""
    numerator, denominator = {}, {0: 1}
    for d in denominators:
        numerator = product_factor(numerator, d, 2, -MARK)
        for exponent, value in denominator.items():
            key = exponent + d
            numerator[key] = (numerator.get(key, 0) + (d + 6)*MARK*value) % RING
        denominator = product_factor(denominator, d, 2, -MARK)
    marker = MARK
    for radix, digit in steps:
        for d in denominators:
            numerator = product_factor(numerator, d, radix, marker)
        numerator = {i//radix: c for i, c in numerator.items() if i % radix == digit}
        marker = pow(marker, radix, RING)
    return numerator


def sparse_sections(y, count, schedule):
    steps, modulus, residue = first_crossing(y, count, schedule)
    denominators = [y + offset(i) for i in range(count)]
    numerator = {}
    occupied = set()
    characteristic_three = 0
    for j, d in enumerate(denominators):
        assert (d + 6) % Q and d % 3 == 1
        u = residue * pow(d, -1, modulus) % modulus
        shift = (u*d - residue) // modulus
        # Count individual subset multiplicities prior to reducing coefficients.
        bands = {(shift, 0): 1}
        for i, other in enumerate(denominators):
            if i != j:
                for (e, size), total in list(bands.items()):
                    key = (e + other, size + 1)
                    bands[key] = bands.get(key, 0) + total
        for (e, size), total in bands.items():
            assert e not in occupied
            occupied.add(e)
            characteristic_three += int(total % 3 != 0)
            value = (d + 6) * pow(MARK, u + modulus*size, RING)
            value = (-1)**size * total * value % RING
            if value:
                numerator[e] = value
    assert len(numerator) >= count**3//2
    odd_nonzero = sum(comb(count, r) % 3 != 0 for r in range(1, count, 2))
    assert characteristic_three >= count**2 * odd_nonzero
    if count <= 4:
        assert numerator == literal_numerator(denominators, steps)
    return len(numerator), characteristic_three


def inputs(count):
    base = lcm(*(i for i in range(1, 6*count) if gcd(i, 6) == 1))
    h = base**2
    m = max(21, h.bit_length() + 2)
    return h << (m if m % 2 else m + 1)


def check_sections():
    expected = {2: (4, 4), 4: (32, 32), 8: (548, 464), 16: (9724, 7016)}
    for count, support in expected.items():
        y = inputs(count)
        schedules = ((2,), (3,), (2, 3), (2, 2, 2, 3), (3, 2, 2, 2, 2))
        results = {sparse_sections(y, count, schedule) for schedule in schedules}
        assert results == {support}
        print("K, support modulo Q² and in characteristic three", count, *support)


def check_cancellation():
    y = 7040
    steps, _, _ = first_crossing(y, 2, (3,))
    d = [y + offset(i) for i in range(2)]
    raw = literal_numerator(d, steps)
    first, second = sorted(raw)[:2]
    x = nmod_poly([0, 1], Q)
    numerator = nmod_poly([raw.get(i, 0) for i in range(max(raw) + 1)], Q)
    denominator = (1 - x**d[0])*(1 - x**d[1])
    common = numerator.gcd(denominator)
    assert common == x - 1
    reduced = (numerator // common).coeffs()
    assert all(reduced[first:second])
    support = sum(bool(c) for c in reduced)
    assert (len(raw), support) == (4, 9396)
    print("Cancellation, support before and after, first gap", len(raw), support, second - first)


def check_rational_jumps():
    """On small batches represent the actual inverse shifts on changing groups."""
    exact = changes = predictions = 0
    for count in (4, 8, 16):
        y = inputs(count)
        labels = [1 + y//offset(i) for i in range(count)]
        previous = []
        for t in range((y//2).bit_length() - 1, -1, -1):
            prefix = (y//2) >> t
            if prefix <= y.bit_length():
                continue
            if prefix.bit_length() > 64 and t >= 5:
                previous = []
                continue
            current = []
            for label in range(3):
                group = {i for i in range(count) if (i//(1 + t % 3)) % 3 == label}
                if not group:
                    continue
                if prefix < 8*y.bit_length():
                    # Use the literal constant model -Y/3^k to test exact transitions.
                    slope, c, intercept = 0, -y, 3**prefix
                else:
                    modulus = prod(labels[i] for i in group)
                    root = -(y + 5)*pow(6, -1, modulus) % modulus
                    shift = -y * pow(3, -prefix, modulus) % modulus
                    # P(T) = T+c, Q(T) = T+1 with P(root)/Q(root) = shift mod modulus.
                    slope, intercept = 1, 1
                    c = (shift*(root + 1) - root) % modulus
                constant = -slope*(y + 5)
                ratio = Fraction(-y*(constant + 6*intercept), constant + 6*c)
                a, b = ratio.as_integer_ratio()
                height = 1 + (max(abs(a), b) - 1).bit_length()
                for i in group:
                    n = labels[i]
                    local_shift = -y * pow(3, -prefix, y + offset(i)) % (y + offset(i))
                    assert (slope*i+c - local_shift*(slope*i+intercept)) % n == 0
                    assert a % n == b*pow(3, prefix, n) % n and gcd(b, n) == 1
                    predictions += 1
                for old_group, old_a, old_b, old_height in previous:
                    common = group & old_group
                    if not common:
                        continue
                    delta = a*old_b**2 - 3**(prefix % 2)*old_a**2*b
                    product = prod(labels[i] for i in common)
                    assert delta % product == 0
                    if delta:
                        assert product.bit_length() <= 2*old_height + height
                        changes += 1
                    else:
                        exact += 1
                current.append((group, a, b, height))
            previous = current
    assert (predictions, exact, changes) == (1696, 36, 1000)
    print("Shift predictions, exact and nonexact transitions", predictions, exact, changes)


def full_bounds():
    # Lucas's theorem gives the number of nonzero binomials in row K modulo three.
    nonzero, k = 1, COUNT
    while k:
        k, digit = divmod(k, 3)
        nonzero *= digit + 1
    assert nonzero == 1296
    assert 18*COUNT*(COUNT + 1)*LIMIT < 1 << 80
    assert 18*COUNT < 1 << 28 and COUNT*LIMIT < 1 << 49
    assert (1 << 52) > COUNT*LOWER
    print("Full support lower bounds", COUNT**3//2, COUNT**2 * (nonzero//2))

    base = odd_lcm(LIMIT)
    while base % 3 == 0:
        base //= 3
    h = int(base * base)
    del base
    assert h.bit_length() + POWER == WIDTH and h % 6 == 1
    assert h.bit_length() < POWER - 1 and WIDTH - 1 - LIMIT.bit_length() == LOWER
    y_mod = h % Q * pow(2, POWER, Q) % Q
    start = ((y_mod + 5)*pow(6, -1, Q)) % Q
    assert 0 < start and start + COUNT < Q
    blocks, skipped = divmod(h.bit_length(), 64)
    assert skipped == 33 and 2**skipped > WIDTH
    words = h.to_bytes((h.bit_length() + 7)//8, "little")
    # Each 64-bit word accounts for 64 prefix states and 63 transitions.
    # Inspect the eleven bits immediately below the word's leading bit.
    active = sum(0 < ((word >> 52) & 2047) < 2047
                 for word, in iter_unpack("<Q", memoryview(words)[:8*blocks]))
    assert active == 2_266_956
    print("Full blocks, mixed blocks", blocks, active)
    for groups in (1, 76, 256):
        divisor = 2 if groups == 1 else 3*groups
        average = Fraction(active*COUNT*LOWER, divisor*WIDTH*(WIDTH-1))
        if groups == 76:
            assert average > 251 and groups*(3*WIDTH + 2) < 229*WIDTH
        print("Group cap, unconditional lower bound in widths per state", groups, float(average))
    conditional = Fraction(COUNT*LOWER, 2*53*WIDTH)
    print("One group, successful 53-state lower bound in widths per state", float(conditional))


if __name__ == "__main__":
    check_sections()
    check_cancellation()
    check_rational_jumps()
    full_bounds()
