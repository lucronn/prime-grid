"""Signed odd-root values, a cubic Taylor law and sharp interpolation costs."""
from math import isqrt
from time import process_time

from flint import ctx, fmpz

from grid_translate_family import E, R


DEPTH = (E-3)//2
PERIODS = (3, 5, 7, 9, 15, 31, 43, 61)


def transfer(period):
    """Normalize by 2^-m and discard the first sign in each state."""
    inv = (period+1)//2

    def reduced(x, y, z):
        return min(x % period, -x % period), y % period, z % period

    states = [reduced(2, 1, 1)]
    indexed = {states[0]: 0}
    rows = []
    for x, y, z in states:
        assert (x*x+3*y*y+z*z-8) % period == 0
        row = 0
        for signed in (x, -x):
            point = reduced(z, inv*(signed-y), inv*(signed+3*y))
            if point not in indexed:
                indexed[point] = len(states)
                states.append(point)
            row ^= 1 << indexed[point]
        rows.append(row)
    return states, rows


def apply(bits, rows):
    answer = 0
    while bits:
        bit = bits & -bits
        answer ^= rows[bit.bit_length()-1]
        bits ^= bit
    return answer


def recurrence(rows):
    basis = {}
    values = []
    vector = 1
    while True:
        code = 1 << len(values)
        test = vector
        while test:
            pos = test.bit_length()-1
            if pos not in basis:
                break
            prior, relation = basis[pos]
            test ^= prior
            code ^= relation
        if not test:
            assert apply(code ^ (1 << len(values)), values) == vector
            return code, values
        basis[test.bit_length()-1] = test, code
        values.append(vector)
        vector = apply(vector, rows)


def reduce_poly(x, mod):
    while x.bit_length() >= mod.bit_length():
        x ^= mod << (x.bit_length()-mod.bit_length())
    return x


def power_x(exponent, mod):
    answer = 1
    for digit in bin(exponent)[2:]:
        square = 0
        while answer:
            bit = answer & -answer
            answer ^= bit
            square |= 1 << (2*(bit.bit_length()-1))
        answer = reduce_poly(square << int(digit), mod)
    return answer


def folded(period, m, states, relation, values):
    scale = pow(2, m, period)
    inv = pow(4, -1, period)
    projected = [1 << ((scale*z-1)*inv % period) for _, _, z in states]
    return apply(apply(power_x(m, relation), values), projected)


def times(left, right):
    total = 0
    while right:
        bit = right & -right
        total ^= left << (bit.bit_length()-1)
        right ^= bit
    return total


def substitute(value, modulus):
    """Evaluate a binary polynomial at 1+X, modulo a small polynomial."""
    result = 0
    for digit in bin(value)[2:]:
        result = reduce_poly(result ^ (result << 1) ^ int(digit), modulus)
    return result


def direct(depth):
    """Full divisor-pair labels, independent of sphere or class-number transfers."""
    height = 1 << (2*depth+3)
    bound = isqrt(height)
    for t in range(-bound+(bound+1) % 4, bound+1, 4):
        n = height-t*t
        if int(fmpz(n).divisor_sigma(0))//2 % 2:
            yield (t-1)//4


def check_taylor(depth, labels):
    """Expand F(zeta + zeta^2 x) in the basis 1,zeta through degree depth."""
    plain = cubic = 0
    limit = 1 << depth.bit_length()
    for c in labels:
        # For i < limit, even a negative exponent can be reduced modulo limit.
        exponents = c % limit
        coefficients = 1
        while exponents:
            bit = exponents & -exponents
            coefficients ^= coefficients << bit
            exponents ^= bit
        # (1+zeta)^C equals 1, 1+zeta or zeta according to C mod 3.
        if c % 3 != 2:
            plain ^= coefficients
        if c % 3:
            cubic ^= coefficients
    keep = (1 << (depth+1))-1
    assert plain & keep == 1 << depth
    correction = ((depth+1)//2) % 2
    assert cubic & keep == 1 ^ (correction << (depth-1))


def powered_transfer():
    started = process_time()
    tables = {}
    for period in PERIODS:
        states, rows = transfer(period)
        relation, values = recurrence(rows)
        tables[period] = states, relation, values
        bins = folded(period, DEPTH, *tables[period])
        print("Period, signed states, recurrence degree, folded bits",
              period, len(states), len(values), hex(bins))
    print("Transfer CPU ms", 1000*(process_time()-started))

    for depth in range(1, 16):
        labels = list(direct(depth))
        check_taylor(depth, labels)
        for period in PERIODS:
            reference = 0
            for c in labels:
                if c % 3 != 2:
                    reference ^= 1 << (c % period)
            assert folded(period, depth, *tables[period]) == reference
    print("Divisor-based Taylor checks and signed-bin comparisons", 15, 15*len(PERIODS))
    for order, period in ((3, 3), (5, 15), (7, 7)):
        phi = (1 << order)-1
        assert substitute(1 << period, phi) == 1
        bins = folded(period, DEPTH, *tables[period])
        print("Primitive X order, beta period, eligible value modulo Phi",
              order, period, hex(substitute(bins, phi)))


def simple_polynomial(degree, period, h):
    """All roots are nonzero and different from one, with multiplicity one."""
    assert degree >= period+2 and period % 2 == 0
    a = (1 << (degree-period)) ^ int(h > 0)
    if h % 2 == degree % 2 == 0:
        a ^= 2
    result = (1 << h) ^ a ^ (a << period)
    assert result.bit_length() == degree+1
    assert result & 1 and result.bit_count() % 2
    derivative = sum(((result >> i) & 1) << (i-1) for i in range(1, degree+1, 2))
    u, v = result, derivative
    while v:
        u, v = v, reduce_poly(u, v)
    assert u == 1
    return result


def interpolation_checks():
    checked = 0
    for period in (4, 8, 16, 32, 64):
        for length in (3*period+4, 3*period+5):
            for spacing in (period, period//2):
                degree = length-spacing+1
                for target in range(period):
                    targets = 1 << target
                    if spacing != period:
                        targets |= 1 << ((target+spacing) % period)
                    h = (target+1) % period
                    probe = simple_polynomial(degree, period, h)
                    ring = (1 << period)+1
                    assert reduce_poly(probe, ring) == 1 << h
                    for shift in range(length-degree):
                        assert reduce_poly(probe << shift, ring) & targets == 0
                    weaker = simple_polynomial(degree-1, period, h)
                    moments = (1 << spacing)-1
                    ambiguity = times(weaker, moments)
                    assert ambiguity.bit_length() == length
                    assert reduce_poly(ambiguity, weaker) == reduce_poly(ambiguity, moments) == 0
                    assert (reduce_poly(ambiguity, ring) & targets).bit_count() == 1
                    checked += 1
    print("Sharp one-group and two-group threshold controls", checked)


def scale():
    assert (E, DEPTH, R) == (332_192_841, 166_096_419, 166_096_393)
    assert DEPTH % 4 == 3 and DEPTH % 3 == 0
    assert 2**27 < DEPTH < 2**28 < 2*DEPTH+1
    assert 2**27 % 3 == 2 and 2**28 % 3 == 1
    # sqrt(2) > 7/5 and L = 2^(depth-26).
    assert 7**2 < 2*5**2 and DEPTH-R == 26
    assert 7/5-2**-26 > 1.3 and 7/15-2**-26 > 0.4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for these checks")
    ctx.threads = 1
    powered_transfer()
    interpolation_checks()
    scale()
