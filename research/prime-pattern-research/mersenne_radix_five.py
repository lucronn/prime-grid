"""CPU reference for a packed 5 x power-of-two Mersenne squaring transform."""

from dataclasses import dataclass
from math import exp, expm1, gcd, isqrt, log
from random import Random

P19 = 2**19-1
P31 = 2**31-1
P61 = 2**61-1
MODULUS = P31*P61
SIZE = 10 << 20


@dataclass(frozen=True, slots=True)
class Pair:
    """a + i*b, with i^2 = -1. All underlying primes are 3 mod 4."""
    a: int
    b: int
    q: int

    def __add__(self, other):
        return Pair((self.a+other.a) % self.q, (self.b+other.b) % self.q, self.q)

    def __sub__(self, other):
        return Pair((self.a-other.a) % self.q, (self.b-other.b) % self.q, self.q)

    def __mul__(self, other):
        if isinstance(other, int):
            return Pair(self.a*other % self.q, self.b*other % self.q, self.q)
        x = self.a*other.a - self.b*other.b
        y = self.b*other.a + self.a*other.b
        return Pair(x % self.q, y % self.q, self.q)

    def conjugate(self):
        return Pair(self.a, -self.b % self.q, self.q)

    def power(self, e):
        out = Pair(1, 0, self.q)
        x = self
        while e:
            if e & 1:
                out = out*x
            e >>= 1
            x = x*x
        return out


def root(q, length):
    """An exact binary root with conjugate equal to its inverse."""
    assert length >= 2 and length & (length-1) == 0 and (q+1) % length == 0
    for a in range(1, 32):
        w = Pair(a, 1, q).power((q*q-1)//length)
        if w.power(length//2) == Pair(q-1, 0, q):
            assert w*w.conjugate() == Pair(1, 0, q)
            return w
    raise AssertionError("binary root not found")


def transform(values, w):
    if len(values) == 1:
        return values
    left = transform(values[::2], w*w)
    right = transform(values[1::2], w*w)
    v = Pair(1, 0, w.q)
    for i in range(len(left)):
        a, b = left[i], right[i]*v
        left[i], right[i] = a+b, a-b
        v = v*w
    return left+right


def quadratic_roots(q):
    """b = (-1 ± sqrt(5))/2. The square root is imaginary for M19 and M31."""
    half = (q+1)//2
    plus = Pair(half-1, pow(-5, (q+1)//4, q)*half % q, q)
    minus = plus.conjugate()
    return plus, minus, (plus-minus).power(q**2-2)


ROOTS = {q: quadratic_roots(q) for q in (P19, P31)}
PLUS, MINUS, INV_DIFF = ROOTS[P31]
HALF = (P31+1)//2
FIFTH = pow(3, (P61-1)//5, P61)


def split31(v):
    """Evaluate at 1 and reduce modulo z^2 - b*z + 1 for the two b values."""
    plus, minus, _ = ROOTS[v[0].q]
    a = v[0]-v[2]
    c = v[1]-v[4]
    da = v[4]-v[3]
    dc = v[2]-v[3]
    return [sum(v[1:], v[0]), a+plus*da, c+plus*dc, a+minus*da, c+minus*dc]


def join31(v):
    total, ap, cp, am, cm = v
    plus, _, inverse = ROOTS[total.q]
    da, dc = (ap-am)*inverse, (cp-cm)*inverse
    a, c = ap-plus*da, cp-plus*dc
    v3 = (total-a-c-(da+dc)*2)*pow(5, -1, total.q)
    v2, v4 = v3+dc, v3+da
    return [v2+a, v4+c, v2, v3, v4]


def mix61(v, inverse=False):
    """Ordinary scalar fifth roots suffice on the second modulus."""
    w = pow(FIFTH, -1, P61) if inverse else FIFTH
    scale = pow(5, -1, P61) if inverse else 1
    return [sum((v[r]*pow(w, r*k, P61) for r in range(1, 5)), v[0])*scale
            for k in range(5)]


def slot_product(left, right, square):
    if left[0].q == P61:
        return [x*y for x, y in zip(left, right, strict=True)]
    out = [left[0]*right[0]]
    plus, minus, _ = ROOTS[left[0].q]
    for j, b in ((1, plus), (3, minus)):
        a, c = left[j:j+2]
        if square:
            out.extend(((a-c)*(a+c), c*(a*2+b*c)))
        else:
            u, v = right[j:j+2]
            first, last = a*u, c*v
            out.extend((first-last, (a+c)*(u+v)-first-last+b*last))
    return out


def times_z(v):
    if v[0].q == P61:
        return [x*pow(FIFTH, i, P61) for i, x in enumerate(v)]
    plus, minus, _ = ROOTS[v[0].q]
    return [v[0], v[2]*-1, v[1]+plus*v[2], v[4]*-1, v[3]+minus*v[4]]


def odd_part(u, reverse, swap):
    # Conjugation swaps the two quadratic factors, even when k == -k.
    if u[0].q in ROOTS and swap:
        reverse = [reverse[i] for i in (0, 3, 4, 1, 2)]
    q = u[0].q
    div_2i = Pair(0, (q-1)//2, q)
    return [(x-y.conjugate())*div_2i for x, y in zip(u, reverse, strict=True)]


def weighted_product(x, y, bits, *, swap=True, inverse_swap=True):
    """Return the normalized Mersenne convolution coefficients in one field."""
    q = 2**bits-1
    n = len(x)
    length = n//10
    assert len(y) == n == 10*length
    w = root(q, length)
    square = x is y
    forward = split31 if q in ROOTS else mix61

    def image(digits):
        rows = [[None]*length for _ in range(5)]
        for j in range(n//2):
            rows[j%5][j%length] = Pair(digits[2*j], digits[2*j+1], q)
        spectra = [transform(row, w) for row in rows]
        return [forward(v) for v in zip(*spectra, strict=True)]

    first = image(x)
    second = first if square else image(y)
    packed = []
    phase = Pair(1, 0, q)
    for k in range(length):
        u, v = first[k], second[k]
        b = odd_part(u, first[-k], swap)
        d = b if square else odd_part(v, second[-k], swap)
        plain = slot_product(u, v, square)
        correction = slot_product(b, d, square)
        shift = times_z(correction)
        # (A+iB)(C+iD) + (1+phase*z)BD accounts for the carry from odd+odd.
        value = [plain[j]+correction[j]+shift[j]*phase for j in range(5)]
        # PRPLL uses the forward transform a second time. SWAP_XY is
        # i*conjugate, so the two quadratic factors exchange places again.
        packed.append([Pair(z.b, z.a, q) for z in value])
        phase = phase*w
    columns = [transform(list(row), w) for row in zip(*packed, strict=True)]
    rows = []
    for v in zip(*columns, strict=True):
        if q in ROOTS:
            if inverse_swap:
                v = [v[i] for i in (0, 3, 4, 1, 2)]
            rows.append(join31(v))
        else:
            rows.append(mix61(v, True))
    scale = pow(length, -1, q)
    result = []
    for j in range(n//2):
        z = rows[j%length][j%5]*scale
        result.extend((z.b, z.a))
    return result


def origins(n, p):
    return [(j*p+n-1)//n for j in range(n+1)]


def coefficients(x, y, p, *, swap=True, inverse_swap=True):
    n = len(x)
    e = origins(n, p)
    residues = []
    for bits in (31, 61):
        q = 2**bits-1
        step = p*pow(n, -1, bits) % bits
        shift = [(e[i]-i*step) % bits for i in range(n)]
        left = [(v << s) % q for v, s in zip(x, shift, strict=True)]
        right = left if x is y else [(v << s) % q for v, s in zip(y, shift, strict=True)]
        result = weighted_product(left, right, bits, swap=swap, inverse_swap=inverse_swap)
        residues.append([(v << (bits-s)) % q for v, s in zip(result, shift, strict=True)])
    inverse = pow(P31, -1, P61)
    recovered = []
    for a, b in zip(*residues, strict=True):
        v = a + P31*((b-a)*inverse % P61)
        recovered.append(v-MODULUS if 2*v > MODULUS else v)
    return recovered


def direct(x, y, e):
    """Independent unreduced integer sums, including the one-bit weight corrections."""
    n, p = len(x), e[-1]
    exact = [0]*n
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            k = (i+j) % n
            shift = e[i]+e[j]-e[k]-p*((i+j)//n)
            assert shift in (0, 1)
            exact[k] += (a*b) << shift
    return exact


def value(x, e):
    return sum(v << s for v, s in zip(x, e[:-1], strict=True)) % ((1 << e[-1])-1)


def extend_square(x, centered, e):
    """Lift a square coefficient from a centered CRT interval to (-Q,Q) using its parity."""
    n = len(x)
    out = []
    for k, c in enumerate(centered):
        parity = 0
        if k % 2 == 0:
            j = k//2
            if 2*e[j] != e[k]:
                j += n//2
            assert 2*e[j] == e[k]+(2*j//n)*e[-1]
            parity = x[j] % 2
        if c % 2 != parity:
            if not c:
                raise ValueError("no lift within the assumed range")
            c += MODULUS if c < 0 else -MODULUS
        out.append(c)
    return out


def parity_trials():
    """Force real positive and negative single wraps, then exceed the parity limit."""
    positive = negative = failed = 0
    for n in (20, 40, 80, 160, 320):
        p = 46*n+1
        e = origins(n, p)
        size = isqrt(3*MODULUS//(4*(2*n-1)))
        assert size < 2**45
        for x in ([-size]*n, [size if i <= n//2 else -size for i in range(n)]):
            expected = direct(x, x, e)
            assert max(map(abs, expected)) < MODULUS
            centered = coefficients(x, x, p)
            assert centered != expected
            positive += sum(2*v > MODULUS for v in expected)
            negative += sum(2*v < -MODULUS for v in expected)
            assert extend_square(x, centered, e) == expected
        corner = [-(2**45)]*n
        exact = direct(corner, corner, e)
        assert exact[0] > MODULUS
        failed += extend_square(corner, coefficients(corner, corner, p), e) != exact
    assert positive and negative and failed == 5
    print("positive, negative lifts and out-of-range failures", positive, negative, failed)


def controls():
    assert (P31**2-1) % 5 != 0 and FIFTH != 1 and pow(FIFTH, 5, P61) == 1
    assert PLUS*PLUS+PLUS == MINUS*MINUS+MINUS == Pair(1, 0, P31)
    rng = Random(332268407)
    cases = mismatches = inverse_mismatches = inputs = 0
    for length in (2, 4, 8, 16, 32, 64):
        n = 10*length
        for p in (35*n+1, 37*n-1, 39*n-1, 39*n+n//10+1):
            e = origins(n, p)
            limits = [1 << (e[i+1]-e[i]-1) for i in range(n)]
            x = [rng.randrange(-d, d) for d in limits]
            y = [rng.randrange(-d, d) for d in limits]
            corner = [-d for d in limits]
            impulse = [0]*(n-1)+[limits[-1]-1]
            for a, b in ((x, x), (x, y), (corner, corner), (impulse, impulse)):
                expected = direct(a, b, e)
                assert 2*max(map(abs, expected)) < MODULUS
                actual = coefficients(a, b, p)
                assert actual == expected
                assert value(actual, e) == value(a, e)*value(b, e) % ((1 << p)-1)
                cases += 1
                inputs += n
            expected = direct(x, x, e)
            mismatches += coefficients(x, x, p, swap=False) != expected
            inverse_mismatches += coefficients(x, x, p, inverse_swap=False) != expected
    assert mismatches == inverse_mismatches == 24
    print("products", cases, "coefficients", inputs,
          "broken conjugations caught", mismatches, inverse_mismatches)


def chains():
    """End-to-end base-3 and deterministic Lucas-Lehmer controls."""
    n = 20
    for p in (607, 769):
        e = origins(n, p)
        half = [1 << (e[i+1]-e[i]-1) for i in range(n)]
        bias = sum(half[i] << e[i] for i in range(n))
        modulus = (1 << p)-1
        for seed, subtract, steps in ((3, 0, p), (4, 2, p-2)):
            x = seed
            for _ in range(steps):
                shifted = (x+bias) % modulus
                digits = [((shifted >> e[i]) & (2*half[i]-1))-half[i] for i in range(n)]
                assert value(digits, e) == x
                result = (value(coefficients(digits, digits, p), e)-subtract) % modulus
                assert result == (x*x-subtract) % modulus
                x = result
            if seed == 3:
                assert x == pow(3, 1 << p, modulus)
            assert (x == (9 if seed == 3 else 0)) == (p == 607)
            print("chain p, seed, steps, final low word", p, seed, steps, hex(x % 2**64))


def line_layout():
    """Each quadratically coupled group handles two lines from each factor."""
    for width, height in ((512, 1024), (1024, 512)):
        lines = 2*width
        length = lines*height
        assert 10*length == SIZE
        assigned = set()
        for u in range(lines):
            opposite = (-u) % lines
            group = [(1, u), (2, u), (3, opposite), (4, opposite)]
            assert not assigned.intersection(group)
            assigned.update(group)
            for v in range(height):
                reverse = (-v-(u != 0)) % height
                assert (u+lines*v+opposite+lines*reverse) % length == 0
        assert len(assigned)*height == 4*length
        print("width, height, groups, bytes per four GF31 lines", width, height, lines, 4*height*8)


def envelope(n, p):
    """Bounds for the absolute ordered terms of each weighted integer coefficient."""
    assert gcd(n, p) == 1
    a = 1 << (2*p//n-2)
    r = (2*p) % n
    return 4*a, 4*a*a*(n+3*r)


def corner_zero(n, p):
    """Coefficient zero when each digit equals the negative endpoint of its range."""
    assert gcd(n, p) == 1
    q, r = divmod(p, n)
    both = max(0, 2*r-n-1)
    return (1 << (2*q)) + ((n-1+2*(r-1)+both) << (2*q-1))


def bound_controls():
    cases = 0
    for n in (20, 40, 80):
        for r in range(1, n):
            p = 37*n+r
            if gcd(n, p) != 1:
                continue
            e = origins(n, p)
            limit = [1 << (e[i+1]-e[i]-1) for i in range(n)]
            maximum, squares = envelope(n, p)
            for k in range(n):
                t = (-(k+2)*p) % n
                scale = 1 << ((2*p+t)//n-2)
                observed = []
                for i in range(n):
                    j = (k-i) % n
                    shift = e[i]+e[j]-e[k]-p*((i+j)//n)
                    term = limit[i]*limit[j] << shift
                    assert term == scale << ((-(i+1)*p) % n > t)
                    observed.append(term)
                assert max(observed) <= maximum
                total = sum(v*v for v in observed)
                assert total == scale*scale*(4*n-3*(t+1)) <= squares
                if k == 0:
                    assert sum(observed) == corner_zero(n, p)
                cases += 1
    print("checked absolute coefficient bounds", cases)


def conditional_log10(n, p, radius, *, square=True):
    """Bound over p operations with independent uniform balanced digits within each."""
    maximum, _ = envelope(n, p)
    assert p//n >= 35
    # A conservative normalized moment, rounding up the tiny correction at 35 bits.
    moment = 1/3 + 1e-14
    copies = 2 if square else 1
    # A square can have two diagonals. For products assume both operands independent.
    threshold = radius - (2*maximum if square else 0) - n
    assert threshold > 0
    numerator = threshold**2/2
    remainder = (2*p) % n
    parts = []
    for start, count in ((0, n-remainder), (n-remainder, remainder)):
        if not count:
            continue
        scale = 1 << ((2*p+start)//n-2)
        factor = copies*moment**2*scale**2
        denom = factor*(4*n-3*(start+1)) + (copies*maximum+1)*threshold/3
        # Bound exp(-C/(D-j*delta)) by a geometric sequence using the tangent at j=0.
        slope = numerator*(3*factor)/denom**2
        series = expm1(-count*slope)/expm1(-slope)
        parts.append(log(series)-numerator/denom)
    high = max(parts)
    combined = high + log(sum(exp(value-high) for value in parts))
    return min(0, (log(2*p)+combined)/log(10))


def overflow():
    # A sensitivity calculation. Real PRP digits are generated by a deterministic recurrence.
    n = SIZE
    for p in (369177121, 38*n-1, 39*n-1, 409909919):
        corner = corner_zero(n, p)
        assert 2*corner > MODULUS
        print("p, corner/half range, log10 bounds without and with square parity",
              p, 2*corner/MODULUS, conditional_log10(n, p, MODULUS/2),
              conditional_log10(n, p, MODULUS))
        margin = (2**32+2)*P31
        print("log10 guard thresholds, parity squares and independent products",
              conditional_log10(n, p, 15*MODULUS//16-margin),
              conditional_log10(n, p, 15*MODULUS//32-margin, square=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("controls require assertions")
    controls()
    parity_trials()
    chains()
    line_layout()
    bound_controls()
    overflow()
