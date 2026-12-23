"""Pack two independent field words into four signed-byte sums for the prime test."""
from itertools import product
from random import Random
from typing import NamedTuple

from gfn_discovery_parity_grid import PRIMES

BASE = 256
BOUND = 127
FIELDS = PRIMES[:6]
MASK = (1 << 32)-1


class Gaussian(NamedTuple):
    real: int
    imag: int = 0

    def __add__(self, other):
        return Gaussian(self.real+other.real, self.imag+other.imag)

    def __sub__(self, other):
        return Gaussian(self.real-other.real, self.imag-other.imag)

    def __mul__(self, other):
        if isinstance(other, int):
            return Gaussian(self.real*other, self.imag*other)
        return Gaussian(self.real*other.real-self.imag*other.imag,
                        self.real*other.imag+self.imag*other.real)

    def norm(self):
        return self.real**2+self.imag**2

    def small(self, limit):
        return max(abs(self.real), abs(self.imag)) <= limit

    def nearest(self, other):
        den = other.norm()
        num = self*Gaussian(other.real, -other.imag)
        return Gaussian((num.real+den//2)//den, (num.imag+den//2)//den)

    def exact(self, other):
        ratio = self.nearest(other)
        assert ratio*other == self
        return ratio

    def block(self):
        return ((self.real, -self.imag), (self.imag, self.real))


ZERO = Gaussian(0)
ONE = Gaussian(1)
I = Gaussian(0, 1)
BOX = tuple(Gaussian(r, s) for r, s in product(range(-1, 2), repeat=2))


def bezout(a, b):
    """A Gaussian gcd and its two coefficients."""
    x, y, u, v = ONE, ZERO, ZERO, ONE
    while b != ZERO:
        t = a.nearest(b)
        a, b = b, a-t*b
        x, u = u, x-t*u
        y, v = v, y-t*v
    return a, x, y


def initial_pair(y0, y1, area):
    """Enumerate x0, x1 in the byte square with x0*y1 - x1*y0 = area."""
    g, u, v = bezout(y1, y0)
    if g == ZERO or area.nearest(g)*g != area:
        return
    factor = area.exact(g)
    x0, x1 = u*factor, ZERO-v*factor
    w0, w1 = y0.exact(g), y1.exact(g)
    # All solutions add t*(w0, w1). Bound t using the longer step.
    x, w = (x0, w0) if w0.norm() >= w1.norm() else (x1, w1)
    center = (ZERO-x).nearest(w)
    radius = (BOUND*(abs(w.real)+abs(w.imag))+w.norm()//2)//w.norm()
    for r, s in product(range(-radius, radius+1), repeat=2):
        t = center+Gaussian(r, s)
        first, second = x0+t*w0, x1+t*w1
        if first.small(BOUND) and second.small(BOUND):
            assert first*y1-second*y0 == area
            yield first, second


def extend(first, second, k, a, b, h, limit):
    values = [first, second]
    for extra in (h, h*BASE):
        num = a*values[-2]+b*values[-1]+extra
        next_value = num.nearest(k)
        if not next_value.small(limit) or next_value*k != num:
            return None
        values.append(next_value)
    return tuple(values)


def encoders(q):
    """A small constructive family, with h=(1,s), k=1 or 1+i."""
    for k, a, b in product((ONE, ONE+I), BOX, BOX):
        f = k*BASE**2-b*BASE-a
        target = k*k*q
        pivot = target.nearest(f)
        for delta in BOX:
            area = pivot+delta
            rem = target-f*area
            if not rem.small(2*(BASE+1)*BOUND):
                continue
            base = rem.nearest(Gaussian(BASE))
            for s in (0, 1):
                # Y=y-s*x has homogeneous recurrence and B*Y0-Y1=rem.
                limit = (1+s)*BOUND
                for error in BOX:
                    y0 = base+error
                    y1 = y0*BASE-rem
                    if not y0.small(limit) or not y1.small(limit):
                        continue
                    reduced = extend(y0, y1, k, a, b, ZERO, limit)
                    if reduced is None:
                        continue
                    for first, second in initial_pair(y0, y1, area):
                        x = extend(first, second, k, a, b, ONE, BOUND)
                        if x is None:
                            continue
                        y = tuple(v+u*s for u, v in zip(x, reduced, strict=True))
                        if all(v.small(BOUND) for v in y):
                            assert x[0]*y[1]-x[1]*y[0] == area
                            yield x, y


class Code(NamedTuple):
    x: tuple
    y: tuple
    u: Gaussian
    v: Gaussian
    coefficients: tuple

    def matrices(self):
        # Word order is the four little-endian bytes of word 0, then word 1.
        encode = tuple(tuple(z.block()[r][s] for s in range(2) for z in line)
                       for line in (self.x, self.y) for r in range(2))
        decode = tuple(self.u.block()[i]+self.v.block()[i] for i in range(2))
        return encode, decode

    def bound(self):
        return 128*(sum(map(abs, self.coefficients))+abs(sum(self.coefficients[:3])))


def numerators(q, x, y):
    """Try short Gaussian combinations of two annihilating byte differences."""
    def numerators_at(j):
        return y[j+1]-y[j]*BASE, x[j]*BASE-x[j+1]

    first, second = numerators_at(0), numerators_at(1)
    together = (first[0]+second[0], first[1]+second[1])
    for left, right in (first, second, together):
        g, _, _ = bezout(left, right)
        if g == ZERO:
            continue
        for unit in (ONE, I, ZERO-ONE, ZERO-I):
            u, v = unit*left.exact(g), unit*right.exact(g)
            values = [u*w+v*z for w, z in zip(x, y, strict=True)]
            if any(t.imag for t in values):
                continue
            c = tuple(t.real for t in values)
            if max(c, key=abs) < 0:
                continue
            if c[0] % q == 0 or any((c[j]-BASE*c[j-1]) % q for j in range(1, 4)):
                continue
            code = Code(x, y, u, v, c)
            if code.bound() < 1 << 31:
                yield code


def search(q):
    found = set()
    for x, y in encoders(q):
        found.update(numerators(q, x, y))
    if not found:
        raise ValueError(f"No code found for {q}")
    return min(found, key=lambda code: (code.bound(), code))


def signed(value, bits):
    half = 1 << (bits-1)
    return ((value+half) % (half*2))-half


def verify(q, code):
    """Use plain integer real matrices and a wrapped reconstruction independent of the search."""
    encode, decode = code.matrices()
    assert all(-127 <= c <= 127 for row in encode for c in row)
    for i, row in enumerate(decode):
        for j in range(8):
            z = sum(w*t[j] for w, t in zip(row, encode, strict=True))
            assert z == (code.coefficients[j%4] if j//4 == i else 0)
    bias = [128*sum(row[j] for j in (0, 1, 2, 4, 5, 6)) for row in encode]
    assert max(map(abs, bias))+8*128*127 < 1 << 31
    assert code.bound() < 1 << 31
    scale = code.coefficients[0] % q
    assert scale and all((x-scale*BASE**j) % q == 0 for j, x in enumerate(code.coefficients))
    edges = (-(1 << 31), -q, -1, 0, 1, q, (1 << 31)-1)
    cases = list(product(edges, repeat=2))
    rng = Random(q)
    cases.extend((signed(rng.getrandbits(32), 32), signed(rng.getrandbits(32), 32))
                 for _ in range(256))
    for pair in cases:
        digits = [signed(((x & MASK) ^ 0x00808080) >> (8*j), 8) for x in pair for j in range(4)]
        sums = [b+sum(w*x for w, x in zip(row, digits, strict=True))
                for row, b in zip(encode, bias, strict=True)]
        for row, expected in zip(decode, pair, strict=True):
            total = 0
            for w, x in zip(row, sums, strict=True):
                total = (total+w*x) & MASK
            result = signed(total, 32)
            assert abs(result) <= code.bound() and (result-scale*expected) % q == 0
    print("q", q, "coefficients", code.coefficients, "bound", code.bound(), "pairs", len(cases))
    print("encode", encode, "decode", decode, "bias", bias)


def main():
    for q in FIELDS:
        verify(q, search(q))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
