"""Sparse real-quartic Montgomery arithmetic with an independent scalar oracle."""

from collections import Counter
from dataclasses import dataclass
from math import gcd
from random import Random
from time import process_time

from flint import fmpz, fmpz_poly

from quadratic_line_start import data


ONE = (1, 0, 0, 0)


def add(x, y):
    return tuple(u+v for u, v in zip(x, y))


def sub(x, y):
    return tuple(u-v for u, v in zip(x, y))


def scale(x, n):
    return tuple(a*n for a in x)


def centered(x, base):
    return tuple((a+base//2) % base-base//2 for a in x)


def divide(x, base):
    assert all(a % base == 0 for a in x)
    return tuple(a//base for a in x)


def height(x):
    return max(map(abs, x))


def multiply(x, y):
    """Cosine basis 1, theta, sqrt(2), theta'."""
    a, b, c, d = x
    e, f, g, h = y
    return (a*e+2*(b*f+c*g+d*h),
            a*f+b*e+(b+d)*g+c*(f+h),
            a*g+c*e+b*f-d*h+b*h+d*f,
            a*h+d*e+(b-d)*g+c*(f-h))


def square(x):
    a, b, c, d = x
    return (a*a+2*(b*b+c*c+d*d), 2*(a*b+c*(b+d)),
            2*a*c+b*b-d*d+2*b*d, 2*(a*d+c*(b-d)))


def conjugate(x):
    a, b, c, d = x
    return a, -d, -c, b


def adjugate(x):
    y = conjugate(x)
    z = conjugate(y)
    return multiply(y, multiply(z, conjugate(z)))


def norm(x):
    n, *tail = multiply(x, adjugate(x))
    assert not any(tail)
    return n


def slope(x, sign):
    """Multiply by theta' - sign*sqrt(2) using fixed small constants."""
    a, b, c, d = x
    return (2*(d-sign*c), c-sign*(b+d), b-d-sign*a, a-c-sign*(b-d))


@dataclass(frozen=True)
class Line:
    k: int
    j: int
    m: int
    sign: int

    @property
    def shift(self):
        return self.k-self.j

    @property
    def w(self):
        l = 1 << self.j
        t = (1+self.sign)*l+self.sign*self.m
        return 0, self.sign*l, -t, self.sign*t

    @property
    def gamma(self):
        return add(ONE, scale(self.w, 1 << self.shift))

    def coefficients(self):
        l = 1 << self.j
        p = l*l-2*l*self.m-self.m*self.m
        t = l+self.sign*(l+self.m)
        return 2*l**4-p*p, p, t

    def candidate(self):
        k = 1 << self.k
        x = 1 << self.shift
        b = self.sign-self.m*x
        a, den, r = data(k)
        d = r-(b-k)**2
        return a*a-2*d*d, a, b, d, den

    def apply_w(self, vector):
        a, b, c, d = vector
        theta = 2*b, a+c, b+d, c
        fixed = scale(theta, self.sign << self.j)
        direction = slope(vector, self.sign)
        if self.sign > 0:
            fixed = add(fixed, scale(direction, 2 << self.j))
        return add(fixed, scale(direction, self.m))

    def reduce(self, p):
        x = 1 << self.shift
        y = 1 << (self.j+10)
        lo = centered(p, x)
        hi = divide(sub(p, lo), x)
        carry = sub(hi, self.apply_w(lo))
        digit = centered(carry, y)
        out = sub(divide(sub(carry, digit), y), scale(self.apply_w(digit), x//y))
        return out, lo, digit

    def start(self):
        high, _, _ = self.coefficients()
        divisor = 2*high
        q = tuple(((a << (self.j+11))+divisor//2)//divisor for a in adjugate(self.w))
        assert height(q) < 2**20
        return sub(scale(ONE, 2 << (self.k+10)), multiply(self.gamma, q))

    def is_negative_one(self, state):
        lifted = add(state, scale(ONE, 1 << (self.k+10)))
        return multiply(self.gamma, centered(lifted, 1 << self.shift)) == lifted

    def signed_digits(self):
        high, p, t = self.coefficients()
        blocks = ((high, 4*self.shift-1), (-p*t, 3*self.shift+1),
                  (-(2**(2*self.j)+2*t*t), 2*self.shift))
        # At small sizes adjacent blocks can overlap. Combine their digits
        # with signed carries without scanning the gaps between blocks.
        digits = {}
        for value, start in blocks:
            offset = start
            while value:
                digit = (1 if value > 0 else -1) if value % 2 else 0
                value = (value-digit)//2
                merged = digits.pop(offset, 0)+digit
                if abs(merged) == 2:
                    value += merged//2
                elif merged:
                    digits[offset] = merged
                offset += 1
        return digits


def scalar_map(line):
    n, a, b, d, den = line.candidate()
    if gcd(d, a) > 1 or gcd(b-(1 << line.k), den) > 1:
        return None
    t = -a*pow(d, -1, n) % n
    u = 2*(1 << line.k)+1+t*b
    v = b+(t-1)*((1 << line.k)+1)
    theta = -u*pow(v, -1, n) % n
    return (1, theta, t, (t-1)*theta % n)


def check_reduction(line, p, counts):
    x = 1 << line.shift
    radix = 1 << (line.k+10)
    out, lo, digit = line.reduce(p)
    q = add(lo, scale(digit, x))
    assert scale(out, radix) == sub(p, multiply(q, line.gamma))
    assert centered(q, radix) == centered(sub(p, scale(multiply(p, line.w), x)), radix)
    assert height(out) < 16 << line.k
    counts["reductions"] += 1
    return out


def replay(line, rng, counts):
    n, a, b, d, _ = line.candidate()
    k = 1 << line.k
    x = 1 << line.shift
    radix = k << 10
    high, p, t = line.coefficients()
    assert line.k >= 3*line.j and line.shift >= line.j+10
    assert d == p*x*x+2*t*x and d & -d == 2*x
    assert 2*k**4 < n < 4*k**4 and (n-1) & (1-n) == 8*x*x
    assert norm(line.gamma) == n and norm(line.w) == 2*high
    first = (1, line.sign, 0, 0)
    original = (2*k+1, b, b, k+1)
    assert multiply(multiply(line.gamma, first), (1, 0, 0, 1)) == original
    assert a == 2*k*k-1
    modulus = 4*x*x
    quotient, remainder = divmod((n-1)//modulus, modulus)
    if line.k >= 4*line.j+5:
        assert 3*x*x < remainder < modulus and quotient+1 < remainder
    assert n < modulus**3
    for _ in range(8):
        vector = tuple(rng.randint(-32*k, 32*k) for _ in range(4))
        assert square(vector) == multiply(vector, vector)
        assert line.apply_w(vector) == multiply(vector, line.w)
        check_reduction(line, square(vector), counts)
    digits = line.signed_digits()
    exponent = (n-1)//4
    assert sum(v << i for i, v in digits.items()) == exponent
    assert max(digits) == 4*line.k-1
    assert len(digits) <= 9*line.j+12
    counts["sparse bits"] += len(digits)
    counts["ordinary bits"] += exponent.bit_count()
    state = line.start()
    assert height(state) <= 8*k
    mapping = scalar_map(line)
    if mapping:
        assert sum(x*y for x, y in zip(line.gamma, mapping)) % n == 0
    else:
        counts["gcd rejection"] += 1
    expected = 2
    for i in range(max(digits)-1, -1, -1):
        state = check_reduction(line, square(state), counts)
        bit = digits.get(i, 0)
        if bit == 1:
            state = scale(state, 2)
        if bit == -1:
            parity = tuple(t % 2 for t in state)
            state = divide(add(state, multiply(line.gamma, parity)), 2)
        assert height(state) <= 32*k
        expected = expected*expected % n
        if bit == 1:
            expected = 2*expected % n
        elif bit == -1:
            expected = (expected+n*(expected % 2))//2
        if mapping:
            assert (sum(x*y for x, y in zip(state, mapping))-radix*expected) % n == 0
            counts["scalar states"] += 1
        counts["squares"] += 1
    prime = bool(fmpz(n).is_prime())
    assert pow(2, exponent, n) == expected
    assert line.is_negative_one(state) == (expected == n-1) == prime
    counts["primes"] += prime
    counts["lines"] += 1


def branch_checks():
    polys = fmpz_poly
    start = tuple(polys([i]) for i in (3, -2, 1, 1))
    for sign in (-1, 1):
        w = tuple(polys([u, v]) for u, v in zip(Line(32, 5, 0, sign).w, slope(ONE, sign)))
        gamma = add(ONE, scale(w, 2**27))
        z = start
        for level in range(1, 7):
            branch = multiply(gamma, (1, 0, -1, 1))
            z = add(scale(multiply(square(w), square(z)), 2**12), branch)
            assert max(u.degree() for u in z) == 2**(level+1)-2
    print("Fixed-carry branch checks", 12)


def controls():
    rng = Random(197701)
    counts = Counter()
    for j in range(5, 9):
        for k in (4*j+8, 6*j+12):
            for sign in (-1, 1):
                for m in range(2**(j-3)+1, 2**(j-2), 2):
                    replay(Line(k, j, m, sign), rng, counts)
    for sign in (-1, 1):
        for m in (513, 769, 1023):
            replay(Line(46, 12, m, sign), rng, counts)
    print("Power controls", dict(counts))
    branch_checks()


if __name__ == "__main__":
    start = process_time()
    controls()
    print("CPU", process_time()-start)

