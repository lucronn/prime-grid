"""Exact small squares and physical size bounds for reciprocal prime candidates."""

from collections import Counter
from decimal import Decimal as D, localcontext
from math import ceil, gcd, isqrt, prod
from random import Random


R = 166_096_404
HALF = 5 << 20
OLD = (2**31-1)*(2**61-1)
ORDER = 5 << 31
ONE = (1, 0)


def fold(c, u):
    a, b, d, e = c
    return b-u*a-e, d-a-u*e


def obstruction():
    for size, digit_bits in ((9, 34), (10, 30)):
        n = size << 19
        assert R//n == digit_bits+1
        d = (1 << digit_bits)-1
        m = (n//8-1)*(d//2)*d
        upper = 1+OLD//(m+1)
        print("Mwords, full bits/site, max u, multiplier count",
              size, ((m+1)**4-1).bit_length(), upper, (upper+3)//6)
    cases = 0
    for m in range(1, 8):
        for u in range(3, 16):
            full = range(m+1)
            short = range(min(m+1, u-1))
            images = {fold((a, b, d, e), u) for a in full for e in full
                      for b in short for d in short}
            assert len(images) == ((m+1)*len(short))**2
            cases += 1
    # Build two legal complementary pairs and their collision with zero.
    for n in (8, 16, 40, 80):
        i = n//2-1
        r = 31*n+n//3
        positions = [(j*r+n-1)//n for j in range(4*n)]
        x = [0]*(2*n)
        for col, j in ((0, 0), (2, n//2)):
            k = i+col*n-j
            factor = 1 << (positions[j]+positions[k]-positions[i+col*n])
            assert j % n != k % n and factor in (1, 2)
            x[j], x[k] = 2//factor, 1
        c = raw(x, positions)
        assert c[i::n] == [4, 0, 4, 0]
        pair = fold(c[i::n], 3*OLD)
        assert pair != (0, 0) and all(v % (2*OLD) == 0 for v in pair)
    tried = 0
    for r in range(4, 19):
        length = 1 << r
        for u in range(3, 23):
            modulus = length**2+u*length+1
            for k in range(1, r):
                if u**k >= length:
                    break
                for m in range(k*r, (k+1)*r):
                    assert pow(2, m, modulus) not in (1, modulus-1)
                    tried += 1
    print("injective boxes, local aliases, short embeddings tested", cases, 4, tried)


def mul(a, b, p):
    real, imag = a
    x, y = b
    return (real*x-imag*y) % p, (real*y+imag*x) % p


def power(a, k, p):
    z = ONE
    while k:
        if k & 1:
            z = mul(z, a, p)
        a = mul(a, a, p)
        k //= 2
    return z


def fields():
    found = []
    j = (1 << 61)//ORDER
    while len(found) < 8:
        p = j*ORDER-1
        j -= 1
        if pow(2, p-1, p) != 1:
            continue
        for t in range(1, 40):
            root = power((t, 1), (p*p-1)//ORDER, p)
            x, y = root
            if (x*x+y*y) % p != 1 or power(root, ORDER//2, p) != (p-1, 0):
                continue
            if power(root, ORDER//5, p) == ONE:
                continue
            assert (2**31-1)**2 > p > 2**60
            found.append((p, root))
            break
    print("verified primes and roots", found)
    return found


def split(p, u):
    disc = (u*u-4) % p
    delta = pow(disc, (p+1)//4, p)
    if not delta or delta*delta % p != disc:
        return ()
    return tuple((a-u)*((p+1)//2) % p for a in (delta, -delta))


def twist(field, n, r, t):
    p, root = field
    assert ORDER % (2*n) == 0
    eta = power(root, ORDER//(2*n), p)
    zeta = mul(eta, eta, p)
    target = t*pow(2, -r, p) % p
    sign = pow(target, (p-1)//2, p) != 1
    real = pow(-target if sign else target, pow(n, -1, (p-1)//2), p)
    h = mul((real, 0), eta if sign else ONE, p)
    assert power(h, n, p) == (target, 0)
    assert power(zeta, n//2, p) == (p-1, 0) and power(zeta, n//5, p) != ONE
    return h, zeta, int(sign)


def raw(x, positions):
    c = [0]*(2*len(x))
    for j, a in enumerate(x):
        for k, b in enumerate(x):
            shift = positions[j]+positions[k]-positions[j+k]
            c[j+k] += (a*b) << shift
    return c


def direct(x, offsets, u):
    n = len(x)//2
    c = raw(x, offsets)
    a, b = zip(*(fold(c[j::n], u) for j in range(n)))
    return list(a+b)


def dot(row, values, p):
    a = b = 0
    for (x, y), (v, w) in zip(row, values):
        a += x*v-y*w
        b += x*w+y*v
    return a % p, b % p


class RootChannel:
    def __init__(self, field, n, r, t, offsets, untwisted):
        p = self.p = field[0]
        self.t = t
        h, zeta, self.sign = twist(field, n, r, t)
        if untwisted:
            h, self.sign = ONE, 0
        self.weights = [mul((pow(2, offsets[i], p), 0), power(h, i, p), p)
                        for i in range(n)]
        self.inverse = [mul((pow(n*t, -1, p), 0), power(w, p*p-2, p), p)
                        for w in self.weights]
        roots = [power(zeta, i, p) for i in range(n)]
        self.forward = [[roots[i*j % n] for j in range(n)] for i in range(n)]
        self.reverse = [self.forward[-i] for i in range(n)]

    def square(self, x, check):
        p, t = self.p, self.t
        n = len(x)//2
        data = [mul(w, ((x[i]+t*x[n+i]) % p, 0), p)
                for i, w in enumerate(self.weights)]
        spectrum = [None]*n
        for i, row in enumerate(self.forward):
            j = (-self.sign-i) % n
            if not check and i > j:
                continue
            z = dot(row, data, p)
            if check:
                spectrum[i] = z
            else:
                spectrum[i] = z
                spectrum[j] = z[0], -z[1] % p
        if check:
            for i, (a, b) in enumerate(spectrum):
                assert spectrum[(-self.sign-i) % n] == (a, -b % p)
        squares = [mul(z, z, p) for z in spectrum]
        result = [mul(dot(row, squares, p), w, p)
                  for row, w in zip(self.reverse, self.inverse)]
        assert all(b == 0 for _, b in result)
        return [a for a, _ in result]


class Square:
    def __init__(self, n, r, u, pool, untwisted=False):
        self.n, self.r, self.u = n, r, u
        self.offsets = [(j*r+n-1)//n for j in range(4*n)]
        self.radices = [1 << (self.offsets[j+1]-self.offsets[j]) for j in range(2*n)]
        self.channels = []
        for field in pool:
            roots = split(field[0], u)
            if roots:
                self.channels.append([RootChannel(field, n, r, t, self.offsets, untwisted)
                                      for t in roots])
            if len(self.channels) == 2:
                break
        assert len(self.channels) == 2
        self.modulus = (1 << (2*r))+(u << r)+1

    def coefficients(self, x, check=False):
        rows = []
        for first, second in self.channels:
            p = first.p
            a = first.square(x, check)
            b = second.square(x, check)
            inv = pow(first.t-second.t, -1, p)
            high = [(v-w)*inv % p for v, w in zip(a, b)]
            low = [(v-first.t*w) % p for v, w in zip(a, high)]
            rows.append(low+high)
        p, q = [pair[0].p for pair in self.channels]
        inv = pow(p, -1, q)
        bound = p*q//2
        return [(a+p*((b-a)*inv % q)+bound) % (p*q)-bound
                for a, b in zip(*rows)]

    def value(self, digits, top=0):
        return (top << (2*self.r))+sum(x << e for x, e in zip(digits, self.offsets))

    def prepare(self, digits, top):
        x = digits.copy()
        x[0] -= top
        x[self.n] -= top*self.u
        return x

    def normalize(self, coefficients, scale, test=False):
        values = [scale*x for x in coefficients]
        digits, top = scan(values, self.radices)
        if test:
            assert parallel(values, self.radices, 2**91) == (digits, top)
        values = self.prepare(digits, top)
        digits, top = scan(values, self.radices)
        if test:
            assert parallel(values, self.radices, 2**93) == (digits, top)
        assert -1 <= top <= 1
        return digits, top


def scan(values, radices, carry=0):
    digits = []
    for x, b in zip(values, radices):
        carry, d = divmod(x+carry+b//2, b)
        digits.append(d-b//2)
    return digits, carry


def parallel(values, radices, bound):
    # Local triple sums are independent. Only the single threshold bit propagates.
    groups = []
    end = len(values)//3*3
    for i in range(0, end, 3):
        bases = radices[i:i+3]
        digits, q = scan(values[i:i+3], bases, -bound)
        packed, modulus = 0, 1
        for d, b in zip(digits, bases):
            packed += (d+b//2)*modulus
            modulus *= b
        assert modulus >= 2*bound
        groups.append((packed, modulus, q))
    out = []
    prev = bit = 0
    for j, (packed, modulus, q) in enumerate(groups):
        assert abs(prev+bit) <= bound
        packed += bound+prev+bit
        bit, packed = divmod(packed, modulus)
        assert bit in (0, 1)
        prev = q
        for b in radices[3*j:3*j+3]:
            packed, digit = divmod(packed, b)
            out.append(digit-b//2)
    rest, carry = scan(values[end:], radices[end:], prev+bit)
    return out+rest, carry

def pilot(pool):
    stats = Counter()
    rng = Random(328)
    low = next(u for u in range(3, 100, 6) if sum(bool(split(p, u)) for p, _ in pool) >= 2)
    high = next(u for u in range(2**32-1, 2**32-200, -6)
                if sum(bool(split(p, u)) for p, _ in pool) >= 2)
    assert low % 6 == high % 6 == 3
    for n in (10, 20, 40):
        r = R*n//HALF
        length = 1 << r
        for u in (low, high):
            ctx = Square(n, r, u, pool)
            bad = Square(n, r, u, pool, True)
            p = ctx.channels[0][0].p
            stats["twisted"] += sum(c.sign for pair in ctx.channels for c in pair)
            stats["untwisted sign"] += sum(1-c.sign for pair in ctx.channels for c in pair)
            inputs = [[-b//2 for b in ctx.radices], [b//2-1 for b in ctx.radices],
                      [rng.randrange(-b//2, b//2) for b in ctx.radices]]
            for target in (-(ctx.modulus//2), ctx.modulus//2, length, -length):
                digits, top = scan([target]+[0]*(2*n-1), ctx.radices)
                assert ctx.value(digits, top) == target
                inputs.append(digits)
            for digits in inputs:
                for trit in (-1, 0, 1):
                    x = ctx.prepare(digits, trit)
                    y = ctx.value(digits, trit)
                    assert (ctx.value(x)-y) % ctx.modulus == 0
                    expected = direct(x, ctx.offsets, u)
                    actual = ctx.coefficients(x)
                    assert expected == actual == ctx.coefficients(x, True)
                    stats["sites"] += 2*n
                    stats["single field loss"] += any(abs(v) > p//2 for v in actual)
                    stats["absent twist loss"] += bad.coefficients(x) != expected
                    stats["top loss"] += (ctx.value(digits)-y) % ctx.modulus != 0
                    for scale in (1, 3, 6):
                        out, top = ctx.normalize(actual, scale, True)
                        assert (ctx.value(out, top)*length-scale*y*y) % ctx.modulus == 0
                        stats["squares"] += 1
                        stats["outgoing trit"] += top != 0
            if n == 10 and u == low:
                for base in (3, 6):
                    exponent = (ctx.modulus-1)//2
                    digits = [0]*(2*n)
                    digits[n] = base
                    top = 0
                    value = base
                    for bit in bin(exponent)[3:]:
                        scale = base if bit == "1" else 1
                        coeffs = ctx.coefficients(ctx.prepare(digits, top))
                        digits, top = ctx.normalize(coeffs, scale)
                        value = value*value*scale % ctx.modulus
                        assert (ctx.value(digits, top)-length*value) % ctx.modulus == 0
                        stats["Euler steps"] += 1
                    assert value == pow(base, exponent, ctx.modulus)
                    goal = [0]*(2*n)
                    goal[n] = -1
                    assert (digits == goal and top == 0) == (value == ctx.modulus-1)
                    assert ctx.value(goal) == -length
                    planted = [0]*(2*n)
                    planted[n] = -1
                    assert ctx.normalize(planted, 1, True) == (goal, 0)
                    assert ctx.normalize([-v for v in planted], 1, True) != (goal, 0)
    assert all(stats[k] for k in ("twisted", "untwisted sign", "single field loss",
                                   "absent twist loss", "top loss"))
    print("pilot u", low, high, dict(stats))


def envelope(pool):
    d = 2**31
    u = 2**32-1
    raw_bound = 4*HALF*d*d+8*(d+u)**2
    bound = raw_bound*(u+2)
    assert raw_bound < 2**87 and bound < 2**119
    assert 2*bound < pool[-1][0]*pool[-2][0] and 6*bound < 2**121
    assert 3*R//HALF == 95 and R//HALF == 31
    assert 6*bound+2**91+d < 2**91*d
    assert 2**91*u+2**93+2*d < 2**93*d
    for p, root in pool:
        u0 = next(u0 for u0 in range(3, 300, 6) if split(p, u0))
        for t in split(p, u0):
            assert (t*t+u0*t+1) % p == 0
            twist((p, root), HALF, R, t)
    print("raw, fold, 6x bit lengths", *(v.bit_length() for v in (raw_bound, bound, 6*bound)))
    # A deliberately placed large carry spills out of a balanced endpoint.
    n = 10
    r = R*n//HALF
    ctx = Square(n, r, 3, pool)
    values = [b//2-1 for b in ctx.radices]
    for sign in (-1, 1):
        endpoint = values if sign > 0 else [-b//2 for b in ctx.radices]
        probe = endpoint.copy()
        probe[-1] -= sign*ctx.radices[-1]
        digits, trit = ctx.normalize(probe, 1, True)
        assert trit == sign
        assert (ctx.value(digits, trit)-ctx.value(probe)) % ctx.modulus == 0
    print("forced trits", -1, 1)


def sieve(pool):
    limit = 2**14
    prime = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    primes = [p for p in range(5, limit+1) if prime[p]]
    size = 8192
    for start in (0, 2**27-size):
        live = bytearray([1])*size
        for p in primes:
            t = pow(2, R, p)
            residue = -(t+pow(t, -1, p)+3)*pow(6, -1, p) % p
            first = (residue-start) % p
            live[first::p] = bytes(len(range(first, size, p)))
        # Independently compute the candidates modulo one primorial.
        wheel = prod(primes)
        t = pow(2, R, wheel)
        value = (t*t+(3+6*start)*t+1) % wheel
        hist = [Counter(), Counter()]
        for i in range(size):
            if i % 257 == 0 or i == size-1:
                assert live[i] == (gcd(value, wheel) == 1)
            value = (value+6*t) % wheel
            u = 3+6*(start+i)
            count = sum(bool(split(p, u)) for p, _ in pool)
            hist[0][count] += 1
            hist[1][count] += live[i]
        for name, h in zip(("raw", "wheel"), hist):
            print("panel", start, name, [h[j] for j in range(9)],
                  "eligible", h.total()-h[0]-h[1], "of", h.total())


def price():
    seconds = D(36525)*864
    cutoff = 1448 << 57
    p = D(".577215664901532860606512090082402431").exp()*D(cutoff).ln()/D(2).ln()/(2*R+1)
    tests = ceil(D(".497998").ln()/(1-p).ln())
    scores = [1-(1-p)**j-D(".002002") for j in (tests-1, tests)]
    assert scores[0] < D(".5") <= scores[1]
    print("conditional final list, 1/p, tests, before, after", f"{1/p:.4f}", tests,
          *(f"{s:.12f}" for s in scores))
    # Charge the old, slower ordinary-stride strike calendar through the last band.
    setup = D(2201000)+D(2**27)/1000
    previous = bands = 0
    for power_bits in range(43, 68):
        parts = 64 if power_bits < 64 else 256
        for j in range(parts):
            end = (1 << power_bits)//parts*(parts+j)
            if end > cutoff:
                break
            width = end-previous
            wheel = end > 2**58
            setup += 60+D(6*2**27)*D("5e-8")+(width-1)//8_000_000_000_000+5
            setup += 5760*3600+width*D("4.8e-9")+25 if wheel else 3600+width*D("12.5e-9")
            previous = end
            bands += 1
    log_b = D(cutoff).ln()
    strikes = D("8e-7")*cutoff/log_b*(1+D("1.5")/log_b)
    strikes -= D("2e-7")*2**64/D(2**64).ln()
    assert previous == cutoff and bands == 2219
    service = ceil(setup+strikes)+1
    print("CPU seconds, years", service, f"{service/seconds:.4f}")
    print("packed bits per spectral plane",
          2*HALF*122, "raw linear", 4*HALF*92, "9M", (9 << 20)*92)
    for multiplier in (D(1), D(1220)/828, D(1840)/828):
        square = D(".0066899224")*multiplier
        primary = (2*R-1)*square+1+D(".060")
        replay = (2*R-1)*square+1+D(".090")
        serial = service+75*86400+tests*primary+replay
        print("factor, path days, replay days, GPU years with reserve, serial years",
              *(f"{t:.6f}" for t in (multiplier, primary/86400, replay/86400,
                                       (serial-service)/seconds, serial/seconds)))


if __name__ == "__main__":
    obstruction()
    pool = fields()
    envelope(pool)
    pilot(pool)
    sieve(pool)
    with localcontext() as ctx:
        ctx.prec = 50
        price()
