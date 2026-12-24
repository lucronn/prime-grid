"""Exact twisted split-radix square, packed into four complex coefficient lanes."""

from collections import Counter
from functools import cache
from random import Random

from flint import fmpz

from gfn_dither import center, nearest, square, value
from gfn_discovery_parity_check import R, output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_discovery_parity_kernel import plan


L = 1 << 18
K = R // 4
SEED = 2026122417
INERT = (1_063_780_351, 1_061_683_199, 1_038_090_239)
SPLIT = tuple(q for q in PRIMES if (q - 1) % (4*L) == 0)
ONE = (1, 0)
I = (0, 1)


def times_i(x):
    return -x[1], x[0]


def sign(x, factor):
    return factor*x[0], factor*x[1]


def multiply(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def power(x, n, q):
    result = ONE
    while n:
        if n & 1:
            result = tuple(v % q for v in multiply(result, x))
        x = tuple(v % q for v in multiply(x, x))
        n >>= 1
    return result


@cache
def generator(q, length):
    """Take a compatible 4*length-th root whose length-th power is i."""
    order = 4*length
    assert length >= 2 and length & (length-1) == 0 and fmpz(q).is_prime()
    if (q-1) % order == 0:
        base = next(x for x in range(2, q) if pow(x, (q-1)//2, q) == q-1)
        u = pow(base, (q-1)//order, q)
        v = pow(u, -1, q)
        j = pow(u, length, q)
        # Images u and u^{-1} at i=j and i=-j.
        z = (u+v)*pow(2, -1, q) % q, (u-v)*pow(2*j, -1, q) % q
    else:
        assert q % 4 == 3 and (q+1) % (2*length) == 0
        for a in range(1, q):
            z = power((a, 1), (q*q-1)//order, q)
            if power(z, 2*length, q) == (q-1, 0):
                break
        if power(z, length, q) != I:
            z = power(z, order-1, q)
    assert power(z, length, q) == I
    return z


@cache
def rotation(q, n, j):
    c, s = power(generator(q, n), 4*j+1, q)
    norm = center(c*c+s*s, q)
    assert abs(norm) == 1 and s
    return c, s, norm


@cache
def weights(q, c, s, norm):
    inverse = pow(s, -1, q)
    raw = ((norm*c-1)*inverse, s, (c-1)*inverse)
    result = []
    for w in raw:
        w = center(w, q)
        t = nearest(w*R, q)
        assert w and abs(t) < R//2 and abs(R*w-q*t) <= q//2
        result.append((w, t))
    return result


def bounded(x, q):
    """At most one ordinary correction on the stated input range."""
    h = q//2
    assert abs(x) <= q+h and abs(x) < R//2
    if x > h:
        return x-q
    if x < -h:
        return x+q
    return x


class Transform:
    def __init__(self, q, stats, fault=None, *, separate=False):
        self.q = q
        self.stats = stats
        self.fault = fault
        self.separate = separate

    def shear(self, x, y, pair, guarded):
        w, t = pair
        q = self.q
        bias = 4*x if guarded else 0
        wide = t*y + bias + R//2
        assert -(1 << 63) <= wide < 1 << 63
        h = wide >> 32
        result = x + w*y - q*h
        assert abs(result) < R//2
        self.stats["shears"] += 1
        return result

    def rotate(self, x, root):
        c, s, norm = root
        first, middle, last = weights(self.q, c, s, norm)
        a, b = x
        if self.fault != "norm":
            b *= norm
        a = self.shear(a, b, first, False)
        b = self.shear(b, a, middle, True)
        a = self.shear(a, b, last, True)
        return bounded(a, self.q), bounded(b, self.q)

    def odd(self, u, v, root, backward):
        c, s, norm = root
        if self.separate:
            inverse = norm*c, -norm*s, norm
            if backward:
                a, b = self.butterfly(u, sign(times_i(v), -1))
                return self.rotate(a, inverse), self.rotate(b, root)
            a, b = self.butterfly(self.rotate(u, root), self.rotate(v, inverse))
            return a, times_i(b)

        if backward:
            plane = norm*c, norm*s, norm
        else:
            plane = c, -s, norm
            u, v = self.butterfly(u, sign(v, norm))
            v = times_i(v)
        # The same planar rotation acts separately on real and imaginary parts.
        x = self.rotate((u[0], v[0]), plane)
        y = self.rotate((u[1], v[1]), plane)
        a, b = (x[0], y[0]), (x[1], y[1])
        if backward:
            a, b = self.butterfly(a, sign(times_i(b), -1))
            b = sign(b, norm)
        return a, b

    def butterfly(self, x, y):
        self.stats["scalar sums"] += 4
        plus = bounded(x[0]+y[0], self.q), bounded(x[1]+y[1], self.q)
        minus = bounded(x[0]-y[0], self.q), bounded(x[1]-y[1], self.q)
        return plus, minus

    def forward(self, x):
        n = len(x)
        if n == 1:
            return x
        if n == 2:
            return list(self.butterfly(x[0], self.rotate(x[1], rotation(self.q, n, 0))))
        r = n//4
        even = self.forward(x[::2])
        plus = self.forward(x[1::4])
        seam = x[-1] if self.fault == "seam" else times_i(x[-1])
        minus = self.forward([seam] + x[3:-1:4])
        out = [None]*n
        for j in range(r):
            u, v = self.odd(plus[j], minus[j], rotation(self.q, n, j), False)
            out[j], out[j+2*r] = self.butterfly(even[j], u)
            out[j+r], out[j+3*r] = self.butterfly(even[j+r], v)
        return out

    def inverse(self, y):
        n = len(y)
        if n == 1:
            return y
        if n == 2:
            a, b = self.butterfly(*y)
            c, s, norm = rotation(self.q, n, 0)
            return [a, self.rotate(b, (norm*c, -norm*s, norm))]
        r = n//4
        even, plus, minus = [None]*(2*r), [None]*r, [None]*r
        for j in range(r):
            even[j], u = self.butterfly(y[j], y[j+2*r])
            even[j+r], v = self.butterfly(y[j+r], y[j+3*r])
            plus[j], minus[j] = self.odd(u, v, rotation(self.q, n, j), True)
        out = [None]*n
        out[::2] = self.inverse(even)
        out[1::4] = self.inverse(plus)
        raw = self.inverse(minus)
        out[3::4] = raw[1:] + [sign(times_i(raw[0]), -1)]
        return out

    def finish(self, x):
        q = self.q
        inverse = 2-q if q % 4 == 1 else -2-q
        # For short norm-minus controls q +/- 1 need not contain 2^16.
        if (q*inverse-1) % R:
            inverse = pow(q, -1, R)
        low = center(x*inverse, R)
        y = (x >> 32) - ((low*q) >> 32)
        assert y*R == x-low*q and abs(x) < 1 << 63
        if self.fault == "scale":
            y = -y
        return bounded(y, q)

    def terminal(self, values, root):
        a, b, c, d = values
        e, f = self.rotate(d, root), self.rotate(c, root)
        if self.fault == "wrap":
            e = sign(e, -1)
        da, db, dc = sign(a, 2), sign(b, 2), sign(c, 2)

        def sq(z, twice):
            x, y = z
            return (x+y)*(x-y), twice[0]*y

        def emit(*terms):
            return tuple(self.finish(sum(row)) for row in zip(*terms, strict=True))

        self.stats["wide products"] += 36
        return (emit(sq(a, da), multiply(f, c), multiply(db, e)),
                emit(multiply(da, b), multiply(dc, e)),
                emit(sq(b, db), multiply(da, c), multiply(d, e)),
                emit(multiply(da, d), multiply(db, c)))

    def run(self, words):
        before = self.stats.copy()
        length = len(words)//8
        assert length >= 2 and len(words) == 8*length
        raw = [bounded(x, self.q) for x in words]
        packed = list(zip(raw[:4*length], raw[4*length:], strict=True))
        lanes = [self.forward(packed[j::4]) for j in range(4)]
        for j in range(length):
            result = self.terminal([lane[j] for lane in lanes], rotation(self.q, length, j))
            for lane, z in zip(lanes, result, strict=True):
                lane[j] = z
        for j, lane in enumerate(lanes):
            packed[j::4] = self.inverse(lane)
        e = length.bit_length()-1
        base = (length-(-1)**e)//3
        assert self.stats["scalar sums"] - before["scalar sums"] == 16*length*e
        assert self.stats["shears"] - before["shears"] == 8*(e*length+base) + 6*length
        assert self.stats["wide products"] - before["wide products"] == 36*length
        return [z[k] for k in (0, 1) for z in packed]


def test_controls(rng, stats):
    fields = SPLIT + INERT
    for q in fields:
        tr = Transform(q, stats)
        for j in (0, 1, L//4-1, L//2+5, L-1):
            c, s, norm = rotation(q, L, j)
            assert norm == (-1 if (q+1) % (4*L) == 2*L else 1)
            x, y = (q//2, -(q//2)), (-2, 3)
            u, v = tr.odd(x, y, (c, s, norm), False)
            a, b = multiply(x, (c, s)), multiply(y, (norm*c, -norm*s))
            expected = (tuple(center(t+r, q) for t, r in zip(a, b)),
                        times_i(tuple(center(t-r, q) for t, r in zip(a, b))))
            assert (u, v) == expected
            xx, yy = tr.odd(u, v, (c, s, norm), True)
            assert all((z-2*w) % q == 0 for z, w in zip(xx+yy, x+y))
            stats["physical rotations"] += 1

    # Force norm -1 also at the top of each short test, where using
    # only the physical primes would silently exercise norm +1.
    for e in range(1, 7):
        length = 1 << e
        extra = next(q for k in range(1, 501, 2)
                     if fmpz(q := K-2*k*length-1).is_prime())
        assert rotation(extra, length, 0)[2] == -1
        for q in fields + (extra,):
            n, h = 8*length, q//2
            words = [rng.randrange(1-q, q) for _ in range(n)]
            words[:6] = [h, -h, q-1, 1-q, 0, 1]
            scale = length*pow(R, -1, q)
            expected = [center(t*scale, q) for t in square(words)]
            assert Transform(q, stats).run(words) == expected
            stats["ordered words"] += n
            assert Transform(q, stats, separate=True).run(words) == expected
            stats["separate words"] += n
            if q == extra:
                for fault in ("scale", "wrap", "norm", "seam"):
                    if length == 2 and fault == "seam":
                        continue
                    assert Transform(q, Counter(), fault).run(words) != expected
                    stats["damaged squares"] += 1
        # Each nonzero terminal test exercises the physical-order root too.
        for q in fields:
            root = rotation(q, L, length+3)
            h = q//2
            coeffs = [(rng.randrange(-h, h+1), h) for _ in range(4)]
            actual = Transform(q, stats).terminal(coeffs, root)
            direct = [[0, 0] for _ in range(4)]
            for a, x in enumerate(coeffs):
                for b, y in enumerate(coeffs):
                    term = multiply(x, y)
                    if a+b >= 4:
                        term = multiply(term, root[:2])
                    for k in range(2):
                        direct[(a+b) % 4][k] += term[k]
            assert all((x*R-y) % q == 0 for row, ref in zip(actual, direct)
                       for x, y in zip(row, ref))
            stats["physical terminals"] += 1


def connected(rng, stats):
    p = plan()
    n = 64
    modulus = p.radix**n + 1
    digits = [rng.randrange(1-p.radix, p.radix) for _ in range(n)]
    image = [[center(x*scale, q) for x in digits] for q, _, _, scale in p.fields]
    parity = [x & 1 for x in digits]
    assert sum(q in SPLIT for q, *_ in p.fields) == 6
    for factor in (1, 3, 3, 1)*3:
        raw = square(digits)
        before = p.d*value(digits, p.radix) % modulus
        diagonal = [0 if i & 1 else parity[i//2] ^ parity[(i+n)//2] for i in range(n)]
        assert diagonal == [x & 1 for x in raw]
        planes = []
        for (q, denominator, target, _), plane in zip(p.fields, image, strict=True):
            if q in SPLIT:
                result = Transform(q, stats).run(plane)
                # Only the short-ring harness needs the physical/short length ratio.
                row = [center(x*(L//(n//8)), q) for x in result]
                stats["connected packed words"] += n
            else:
                multiplier = L*pow(R, -1, q)
                row = [center(x*multiplier, q) for x in square(plane)]
            limit = output_limit(q)
            assert all(abs(w) <= limit and (w*denominator-target*x) % q == 0
                       for w, x in zip(row, raw, strict=True))
            planes.append(row)
        data = [p.transport(list(row), b, stats) for row, b in
                zip(zip(*planes, strict=True), diagonal, strict=True)]
        draws = [4, 65532] + [8*rng.randrange(8192)+4 for _ in range(n-2)]
        out = p.project(data, raw, draws, factor, stats)
        digits, parity, image = p.emit(out, factor, stats)
        assert (p.d*value(digits, p.radix)-factor*before**2) % modulus == 0
        assert all((y-x*scale) % q == 0 for (q, _, _, scale), plane in zip(p.fields, image)
                   for x, y in zip(digits, plane))
        stats["connected squares"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the exact square checks")
    rng = Random(SEED)
    counts = Counter()
    assert len(SPLIT) == 37
    test_controls(rng, counts)
    connected(rng, counts)
    print("Existing split, proposed inert, norm-one inert", len(SPLIT), INERT[:2], INERT[2])
    print(dict(counts))
