"""Exact folded-GFN residue carry using two fixed-point quotient projections."""

from fractions import Fraction
from math import ceil, isqrt, log2, prod
from random import Random


LOW = 3_256_033_567
HIGH = 3_536_515_888
R = 1 << 32
F = 1 << 38
GRIDS = {
    20: (59, (1005, 1003, 997, 966, 961, 958, 952, 940, 931, 930, 927,
              918, 913, 906, 900, 897, 895, 892, 883, 882, 877, 876)),
    21: (58, (224, 221, 219, 198, 185, 183, 180, 131, 129, 123, 119, 110)),
}


def nearest(x, denominator):
    return (x + denominator//2)//denominator


def center(x, q):
    return (x+q//2) % q - q//2


def signed_word(x):
    return center(x, R)


def mont(x, q):
    """Signed high-half subtraction. The two low words agree."""
    assert -(1 << 63) <= x < 1 << 63
    m = signed_word(x*(2-q))
    value = (x >> 32) - ((m*q) >> 32)
    assert value*R == x-m*q and -(1 << 31) < value < 1 << 31
    return value


def weight(x, scale, q):
    """Constant Montgomery weight with the low multiplier folded into scale."""
    assert 0 <= x < q
    m = signed_word(x*signed_word(scale*(2-q)))
    t = ((x*scale) >> 32) - ((m*q) >> 32)
    assert abs(t) < q and (t*R-x*scale) % q == 0
    half = q//2
    return t + q*(int(t < -half)-int(t > half))


def fields(level):
    n = 1 << level
    result = [k*n+1 for k in GRIDS[level][1]]
    assert len(result) == len(set(result))
    for q in result:
        assert q < 1 << 30 and all(q % j for j in range(3, isqrt(q)+1, 2))
        assert (q-1)**2 % R == 0
        # The two-term fold needs a primitive n-th root.
        assert any(pow(g, (q-1)//2, q) == q-1 for g in range(2, 128))
    return result


def bounds(level, primes):
    """Certify the complete interval using the two extreme radices."""
    p = GRIDS[level][0]
    n, m, modulus = 1 << level, len(primes), prod(primes)
    small = (256*LOW)**(1 << (23-level))
    large = (256*HIGH)**(1 << (23-level))
    maximum_ratio = Fraction(modulus, small**2)
    load = Fraction(3*n*(5*large//8)**2, modulus)
    terms = sum(q//2 for q in primes)
    total = terms + m//2
    lift_error = Fraction(terms, 2 << p)
    assert load+lift_error < Fraction(1, 2)
    largest_column = max(1 << 29, nearest(1 << p, min(primes)))
    assert max(primes)//2 + largest_column < 1 << 31
    assert (m+1)*(1 << (p-1)) + terms//2 + 1 < 1 << 63
    assert nearest(128*modulus, small**2) < 1 << 31
    v_error = maximum_ratio*(lift_error + Fraction(1, 1 << 31)) + Fraction(1, 512)
    error = v_error + Fraction(total, 2*F)
    radius = Fraction(1, 2)+error
    assert radius + (3*n*Fraction(25, 64)+radius)/small < Fraction(5, 8)

    # V is one signed 31-bit residual times a signed 32-bit constant.
    tail = total*128 + (1 << 61) + F//2
    assert tail < 1 << 63 and (total << 29) + (tail >> 8) + 1 < 1 << 63
    kappa = (total+1)//2 + (1 << 23) + 2
    peak = 0
    for q in primes:
        half = q//2
        z = total*half + kappa
        y = ceil(Fraction(z, R)+Fraction(q, 2))
        final = half**2 + (1+half)*y
        assert max(z, final) < 1 << 63 and y < 1 << 31
        assert Fraction(final, R)+Fraction(q, 2) < q
        peak = max(peak, z)
    print(m, "fields, Q bits, maximum load, projection error bound, dot ceiling",
          log2(modulus), float(load), float(error), peak)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def paired(a):
    return sum(a[j]*a[j+1] for j in range(0, len(a), 2))


def winograd(t, row, common, constant):
    # Intermediate additions use unsigned low 64 bits. The final dot fits signed.
    value = -common-constant
    for j in range(0, len(t), 2):
        a, b = t[j]+row[j+1], t[j+1]+row[j]
        assert max(abs(a), abs(b)) < 1 << 31
        value = (value+a*b) % (R*R)
    return center(value, R*R)


class Carry:
    """Constant tables, followed by the scalar and per-field stages of one carry."""

    def __init__(self, level, primes, d):
        self.p = GRIDS[level][0]
        self.n, self.q = 1 << level, primes
        self.base = (256*d)**(1 << (23-level))
        self.limit = 5*self.base//8
        self.modulus = prod(primes)
        self.parts = [self.modulus//q for q in primes]
        self.reciprocals = [nearest(1 << self.p, q) for q in primes]
        self.ratio = nearest(128*self.modulus, self.base**2)
        # The last entry of each row multiplies -h.
        columns = self.parts+[self.modulus]
        integral = [nearest(x, self.base) for x in columns]
        centered = [x-z*self.base for x, z in zip(columns, integral, strict=True)]
        self.upper = [nearest(x << 30, self.base) for x in centered]
        self.lower = [nearest(x*F, self.base)-(u << 8)
                      for x, u in zip(centered, self.upper, strict=True)]
        self.rows = [[center(x, q) for x in integral] for q in primes]
        self.pairs = [paired(row[:-1]) for row in self.rows]
        self.projection_pairs = [paired(row) for row in
                                 (self.reciprocals, self.upper[:-1], self.lower[:-1])]
        self.constants = [center(part*pow(R, -1, q), q)
                          for q, part in zip(primes, self.parts, strict=True)]
        self.weights = {
            a: [center(a*R**6*pow(part*(self.n//2), -1, q), q)
                for q, part in zip(primes, self.parts, strict=True)] for a in (1, 3)
        }

    def project(self, inputs, multiplier):
        t = [weight(x, scale, q) for x, scale, q in
             zip(inputs, self.weights[multiplier], self.q, strict=True)]
        common = paired(t)
        s = dot(t, self.reciprocals)
        assert s == winograd(t, self.reciprocals, common, self.projection_pairs[0])
        h = nearest(s, 1 << self.p)
        v = ((s-(h << self.p)) >> (self.p-31))*self.ratio
        return t, h, v, common

    def quotient(self, projection, previous):
        t, h, _, common = projection
        u = t+[-h]
        hi, lo = dot(u, self.upper), dot(u, self.lower)
        assert hi == winograd(t, self.upper, common, self.projection_pairs[1])-h*self.upper[-1]
        assert lo == winograd(t, self.lower, common, self.projection_pairs[2])-h*self.lower[-1]
        kappa = (hi + ((lo+previous+F//2) >> 8)) >> 30
        y = []
        for q, row, constant in zip(self.q, self.rows, self.pairs, strict=True):
            value = dot(t, row[:-1])
            assert value == winograd(t, row, common, constant)
            y.append(mont(value-h*row[-1]+kappa, q))
        return y, kappa

    def emit(self, t, y, previous, sign):
        result = []
        for q, c, x, z, old in zip(self.q, self.constants, t, y, previous, strict=True):
            value = x*c - center(self.base, q)*z + sign*old
            result.append(q+mont(value, q))
            assert 0 < result[-1] < 2*q
        return result


def fold(values):
    """Independent signed negacyclic square on a short ring."""
    size = len(values)
    return [sum(a*values[i-j]*(1 if i >= j else -1) for j, a in enumerate(values))
            for i in range(size)]


def represented(digits, base):
    x = 0
    for value in reversed(digits):
        x = base*x+value
    return x % (base**len(digits)+1)


def check(plan, inputs, coeffs, a):
    """Use large integers only on the independent oracle side."""
    base = plan.base
    scaled = [a*x for x in coeffs]
    projections = [plan.project(row, a) for row in inputs]
    residues, quotients = [], []
    for i, (t, h, _, _) in enumerate(projections):
        sign = 1 if i else -1
        assert dot(t, plan.parts)-h*plan.modulus == scaled[i]
        y, kappa = plan.quotient(projections[i], sign*projections[i-1][2])
        # Materialize Z only in the oracle.
        z = dot(t+[-h], [nearest(x, base) for x in plan.parts+[plan.modulus]])+kappa
        exact = base*scaled[i]+sign*scaled[i-1]
        assert 8*abs(z*base**2-exact) < 5*base**2
        assert all((word*R-z) % q == 0 for word, q in zip(y, plan.q, strict=True))
        residues.append(y)
        quotients.append(z)
    outputs, digits = [], []
    for i, (t, _, _, _) in enumerate(projections):
        sign = 1 if i else -1
        row = plan.emit(t, residues[i], residues[i-1], sign)
        digit = scaled[i]+sign*quotients[i-1]-base*quotients[i]
        assert abs(digit) <= plan.limit
        assert all((word*R**2-digit) % q == 0 for word, q in zip(row, plan.q, strict=True))
        outputs.append(row)
        digits.append(digit)
    assert represented(digits, base) == represented(scaled, base)
    # Only force a projection sign control with a large predecessor. A small
    # contribution can round to the same quotient under either sign.
    if abs(coeffs[-1]) == plan.n*plan.limit**2:
        wrong_y, _ = plan.quotient(projections[0], projections[-1][2])
        assert wrong_y != residues[0]
    wrong_row = plan.emit(projections[0][0], residues[0], residues[-1], 1)
    assert any((word*R**2-digits[0]) % q for word, q in zip(wrong_row, plan.q, strict=True))
    return outputs, digits


def exercise(plan, rng):
    n, limit, primes = plan.n, plan.limit, plan.q
    bound = n*limit**2
    values = [bound, -bound, 0, 1, -1]
    for k in (1, 2):
        half = plan.base**k//2
        values.extend(sign*(half+offset) for sign in (-1, 1) for offset in (-1, 0, 1))
    values.extend(rng.randrange(-bound, bound+1) for _ in range(110))
    values.append(bound)
    scales = [(n//2)*pow(R, -5, q) % q for q in primes]
    input_rows = [[x*scale % q for scale, q in zip(scales, primes, strict=True)] for x in values]
    for a in (1, 3):
        check(plan, input_rows, values, a)

    # Feed the emitted words back into actual field squares. The common factor
    # n/2 models the production inverse normalization on a small ring.
    digits = [limit, -limit, 0, 1]+[rng.randrange(-limit, limit+1) for _ in range(12)]
    words = [[x*pow(R, -2, q) % q for q in primes] for x in digits]
    controls = 4
    for step in range(12):
        a = (3, 1)[step % 2]
        inputs = []
        for q, row in zip(primes, zip(*words, strict=True), strict=True):
            factor = (n//2)*pow(R, -1, q) % q
            inputs.append([x*factor % q for x in fold(row)])
        before = represented(digits, plan.base)
        words, digits = check(plan, list(zip(*inputs, strict=True)), fold(digits), a)
        assert represented(digits, plan.base) == a*before**2 % (plan.base**len(digits)+1)
        assert any((w*R-digits[0]) % q for w, q in zip(words[0], primes, strict=True))
        controls += 2
    return 2*len(values)+12*len(digits), controls


def cost(level, m):
    n = 1 << level
    wide = m*m + 6*m + 3
    paired_wide = wide-m*(m+2)//2
    saved_pairs = (6*(1 << 22)-m*n)//2
    saved_butterflies = 6*(1 << 22)*21 - m*n*(level-1)
    saved_halves = 3*saved_butterflies + 13*saved_pairs
    print(m, "dense/paired wide, halves, saved butterflies, saved transform halves",
          wide, paired_wide, 7*m, saved_butterflies, saved_halves)
    print("Product-half delta in 2^20 units, dense/paired",
          [((2*w+7*m)*n - 148*(1 << 22) - saved_halves)/(1 << 20)
           for w in (wide, paired_wide)])


def main():
    rng = Random(20261221593)
    for level in GRIDS:
        primes = fields(level)
        bounds(level, primes)
        cost(level, len(primes))
        for d in (LOW, 3_256_033_660, 3_536_515_844, HIGH):
            tested, controls = exercise(Carry(level, primes, d), rng)
            print("D, digit checks, field checks, negative controls",
                  d, tested, tested*len(primes), controls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    main()
