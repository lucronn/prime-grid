"""One-index parity controls with an explicit final-carry polynomial over F2."""

from collections import Counter
from math import comb, gcd


def coordinates(x, step):
    for a in range(1, x, step):
        if gcd(a, x) == 1:
            b = pow(a, -1, x)
            yield a, b, (a*b-1)//x


def literal(x, step):
    # Disjoint powers in one row. XOR is addition of the binary polynomials.
    result = 0
    for a, _, c in coordinates(x, step):
        result ^= ((1 << (a*x))-1)//((1 << a)-1) << c
    return result


def fold(poly, width):
    remainder = 0
    mask = (1 << width)-1
    while poly:
        remainder ^= poly & mask
        poly >>= width
    return remainder


def shift_one(poly):
    # Transform z to 1+u by a Boolean subset sum of the coefficient bits.
    stride = 1
    while stride < poly.bit_length():
        pattern = (1 << stride)-1
        size = 2*stride
        while size < poly.bit_length():
            pattern |= pattern << size
            size *= 2
        poly ^= (poly >> stride) & pattern
        stride *= 2
    return poly


def direct(x, step):
    return sum((x*x+1) % a == 0 for a in range(1, x+1, step)) % 2


def fixed_lift(x, width):
    power = x & -x
    assert power >= 4*width
    fixed = 0
    for a in range(1, x, power):
        c, remainder = divmod(a*a-1, x)
        if not remainder:
            fixed ^= 1 << ((c-int(2*a > x)) % width)
    return shift_one(fixed) & ((1 << (width-2))-1)


def small():
    cases = extra = collisions = doubled = 0
    witness = None
    seen = {}
    for step in (4, 8, 16):
        for x in range(4*step, 385, 4*step):
            power = x & -x
            poly = literal(x, step)
            assert fold(poly, x) == 0
            bit = direct(x, step)
            assert bit == 1 ^ ((poly >> x) & 1)
            extra += fold(poly, 2*x) == 0
            shifted = shift_one(fold(poly, 2*power))
            assert not shifted & ((1 << power)-1)
            mask = (1 << (step-2))-1
            observed = (shifted >> power) & mask
            assert observed == fixed_lift(x, step)
            if power >= 8*step:
                longer = (shifted >> power) & ((1 << (2*step-2))-1)
                assert longer == fixed_lift(x, 2*step)
                doubled += 1
            assert observed % 2 == int(power == x)
            key = step, power, observed
            if key in seen and seen[key][1] != bit:
                collisions += 1
                if witness is None:
                    witness = key, seen[key], (x, bit)
            seen[key] = x, bit
            cases += 1
    assert extra < cases and collisions
    print("Literal folds, double folds, successive collisions, first", cases, extra, collisions, witness)
    print("Double precision Taylor checks", doubled)


def scaled():
    used = set()
    shifts = (0, 1, 2, 4, 8, 12)
    for length, limit in ((8, 32), (4, 256)):
        step = 2*length
        errors = Counter()
        cases = terms = ones = 0
        example = None
        seen = {}
        collision = None
        for base in range(4, limit+1, 4):
            x = base**(length//2)
            if base % 3 == 0 or x in used or x % (4*step) or x & (x-1) == 0:
                continue
            used.add(x)
            exact = direct(x, step)
            folded = {j: 1 for j in shifts}
            reconstructed = 1
            for a, b, c in coordinates(x, step):
                # Only this j in [0,x) sends the row to a multiple of x.
                j = -c*b % x
                quotient, remainder = divmod(c+a*j, x)
                assert remainder == 0 and 0 <= quotient < a
                reconstructed ^= quotient == 1
                for h in shifts:
                    folded[h] ^= (quotient-1) % (1 << h) == 0
                terms += 1
            assert reconstructed == exact and folded[0] == 1
            power = x & -x
            width = 2*step if power >= 8*step else step
            key = power, fixed_lift(x, width)
            if key in seen and seen[key][1] != exact and collision is None:
                collision = key, seen[key], (base, exact)
            seen[key] = base, exact
            errors.update(h for h in shifts if folded[h] != exact)
            if folded[1] != exact and example is None:
                example = (base, x, exact, folded[1])
            ones += exact
            cases += 1
        print("L, cases, terms, exact ones, errors, first one-bit error", length, cases, terms,
              ones, [errors[h] for h in shifts], example)
        print("Scaled Taylor collision", collision)


def independent_collision():
    # Extract the Taylor coefficients of P directly. The powers of z=1+u
    # repeat every 128 positions at this precision, and two periods cancel.
    masks = [sum((comb(i, k) % 2) << (k-64) for k in range(64, 78))
             for i in range(128)]
    for base, expected in ((56, 1), (152, 0)):
        x = base**2
        vector = 0
        for a, _, c in coordinates(x, 8):
            for j in range(x % 256):
                vector ^= masks[(c+a*j) % 128]
        assert vector == 14 and direct(x, 8) == expected
    x = 14**8
    root = 749_424_129
    assert (root*root-1) % x == 0 and root % 256 == 1 and 2*root > x
    print("Direct Taylor collision and nonzero lift verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all coefficient checks")
    small()
    scaled()
    independent_collision()
