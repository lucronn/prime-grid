"""Compare the twisted split-radix square to direct small-ring arithmetic."""

from cmath import exp
from ctypes import CDLL, c_float
from ctypes.util import find_library
from fractions import Fraction as F
from functools import cache
from math import pi, sin, tan
from random import Random


SEED = 20261223077
FMA = CDLL(find_library("m")).fmaf
FMA.argtypes = (c_float, c_float, c_float)
FMA.restype = c_float


def single(x):
    return c_float(x).value


def rounded(z):
    return complex(single(z.real), single(z.imag))


def centered(size):
    start = -(size//2)
    return range(start, start+size)


@cache
def twiddle(j, size):
    angle = 2*pi*(j+0.25)/size
    assert abs(angle) <= pi/2
    return single(tan(angle/2)), single(sin(angle))


class Arithmetic:
    def __init__(self, fault=None):
        self.results = self.signs = self.pairs = 0
        self.fault = fault

    def split(self, a, b):
        self.results += 4
        return rounded(a+b), rounded(a-b)

    def rotate(self, a, t, s):
        self.results += 3
        x = FMA(-t, a.imag, a.real)
        y = FMA(s, x, a.imag)
        return complex(FMA(-t, y, x), y)

    def forward(self, x):
        n = len(x)
        if n == 1:
            return x
        if n == 2:
            self.pairs += 1
            return list(self.split(x[0], self.rotate(x[1], *twiddle(0, 2))))
        r = n//4
        even = self.forward(x[::2])
        plus = self.forward(x[1::4])
        self.signs += 1
        wrapped = x[-1] if self.fault == "input" else 1j*x[-1]
        minus = self.forward([wrapped]+x[3:-1:4])
        out = [None]*n
        for j in centered(r):
            self.pairs += 1
            t, s = twiddle(j, n)
            a = self.rotate(plus[j], t, s)
            b = self.rotate(minus[j], -t, -s)
            u, v = self.split(a, b)
            out[j], out[j+2*r] = self.split(even[j], u)
            out[j+r], out[j+3*r] = self.split(even[j+r], 1j*v)
        return out

    def inverse(self, y):
        """Conjugate transpose, with the final division postponed."""
        n = len(y)
        if n == 1:
            return y
        if n == 2:
            self.pairs += 1
            t, s = twiddle(0, 2)
            a, b = self.split(*y)
            return [a, self.rotate(b, -t, -s)]
        r = n//4
        even, plus, minus = [None]*(2*r), [None]*r, [None]*r
        for j in centered(r):
            self.pairs += 1
            t, s = twiddle(j, n)
            even[j], u = self.split(y[j], y[j+2*r])
            even[j+r], v = self.split(y[j+r], y[j+3*r])
            a, b = self.split(u, -1j*v)
            plus[j] = self.rotate(a, -t, -s)
            minus[j] = self.rotate(b, t, s)
        out = [None]*n
        out[::2] = self.inverse(even)
        out[1::4] = self.inverse(plus)
        raw = self.inverse(minus)
        self.signs += 1
        out[3::4] = raw[1:]+[raw[0] if self.fault == "output" else -1j*raw[0]]
        return out

    def square(self, x):
        """Return the constant and X parts of (E(X²)+X O(X²))²."""
        m = len(x)
        even, odd = self.forward(x[::2]), self.forward(x[1::2])
        for j in centered(m//2):
            self.pairs += 1
            z = self.rotate(odd[j], *twiddle(j, m))
            a, b = even[j].real, even[j].imag
            c, d = odd[j].real, odd[j].imag
            u, v = z.real, z.imag
            r = FMA(-b, b, single(a*a))
            r = FMA(-v, v, FMA(u, u, r))
            s = single(2*FMA(u, v, single(a*b)))
            even[j] = complex(r, s)
            odd[j] = complex(FMA(-b, d, single(a*c)), FMA(b, c, single(a*d)))
            self.results += 4+3+4
        out = [None]*m
        out[::2] = [rounded(z*(2/m)) for z in self.inverse(even)]
        scale = 2/m if self.fault == "cross" else 4/m
        out[1::2] = [rounded(z*scale) for z in self.inverse(odd)]
        self.results += 2*m
        return out


def bill(log_m):
    """Sum butterfly counts breadth-first, with four child transforms."""
    m = 1 << log_m
    nodes = [0]*log_m
    nodes[-1] = 4
    results, signs, pairs = 18*(m//2), 0, m//2
    for k in reversed(range(2, log_m)):
        packets = nodes[k]*(1 << (k-2))
        results += 18*packets
        signs += nodes[k]
        pairs += packets
        nodes[k-1] += nodes[k]
        nodes[k-2] += 2*nodes[k]
    if log_m >= 2:
        results += 7*nodes[1]
        pairs += nodes[1]
        assert 2*nodes[1]+nodes[0] == 2*m
    e = log_m-1
    assert results == 9*m+4*(3*e*(1 << e)+((1 << e)-(-1)**e)//3)
    assert signs == 4*((2*(1 << e)+(-1)**e-3)//6)
    return results, signs, pairs


def direct(x, inverse=False):
    n = len(x)
    for k in range(n):
        def angle(j):
            return -k*(j+0.25) if inverse else j*(k+0.25)
        yield sum(a*exp(2j*pi*angle(j)/n) for j, a in enumerate(x))


def oracle(digits):
    n = len(digits)
    out = [0]*n
    filled = [(i, a) for i, a in enumerate(digits) if a]
    for i, a in filled:
        for j, b in filled:
            out[(i+j) % n] += a*b if i+j < n else -a*b
    return [x/2**20 for x in out]


def unpack(values):
    return [x.real for x in values]+[x.imag for x in values]


def distance(x, y):
    return max(abs(a-b) for a, b in zip(x, y, strict=True))


def roundoff():
    """Uniform error under correctly rounded roots, no underflow or overflow."""
    u = F(1, 1 << 24)

    def local(t, s, length):
        assert length**2 >= 1+t*t
        a = length+(1+u)*t
        b = 1+s*a*u+(1+u)*s*(length+a*u)
        c = 1+(a+t*b)*u+(1+u)*t*(1+u*(s*a+b))
        return a+length*b+c

    inner = local(F("0.414214"), F("0.707107"), F("1.082394"))
    outer = local(1, 1, F("1.414214"))
    assert inner < F("4.83") and outer < F("7.83")
    square = F("4.5")*u
    assert ((1+u)**4-1)**2+((1+u)**2-1)**2 < square**2
    leg = (1+u)**19*(1+F("4.83")*u)**10
    error = (leg**3*(1+F("7.83")*u)**2*(1+square)*(1+u)**2-1)
    raw = F("0.26")*(1 << 21)*error
    print("Shear bounds in units, relative factor, raw bound",
          float(inner), float(outer), float(error), float(raw))


def controls():
    rng = Random(SEED)
    peak = conv = 0
    direct_count = words = 0
    for log_m in range(1, 11):
        m = 1 << log_m
        for case in range(4):
            digits = [0]*(2*m)
            if m <= 256 and case < 2:
                digits = [rng.randint(-512, 512) for _ in digits]
            else:
                for pos in (0, 1, 2, m-1, m+1, 2*m-1):
                    digits[pos] = rng.choice((-512, -317, 117, 512))
            pairs = [complex(digits[j], digits[m+j])/1024 for j in range(m)]
            if m <= 64:
                for inverse in (False, True):
                    machine = Arithmetic()
                    result = machine.inverse(pairs) if inverse else machine.forward(pairs)
                    peak = max(peak, distance(result, direct(pairs, inverse)))
                    direct_count += m
            machine = Arithmetic()
            expected = oracle(digits)
            result = unpack(machine.square(pairs))
            assert (machine.results, machine.signs, machine.pairs) == bill(log_m)
            conv = max(conv, distance(result, expected))
            words += 2*m
    assert peak < 1e-5 and conv < 5e-5
    print("Direct components and maximum error", direct_count, peak)
    print("Convolution words and maximum error", words, conv)
    values = [rng.randint(-512, 512) for _ in range(64)]
    pairs = [complex(a, b)/1024 for a, b in zip(values[:32], values[32:])]
    for fault in ("input", "output", "cross"):
        error = distance(unpack(Arithmetic(fault).square(pairs)), oracle(values))
        assert error > 0.1
        print("Fault and maximum error", fault, error)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    controls()
    roundoff()
    for k in range(1, 21):
        results, signs, pairs = bill(k)
    n = 1 << 21
    assert (results+signs)/n < 73
    print("Arithmetic, signs, coefficient pairs", results, signs, pairs)
    print("Arithmetic per word, including signs, including correction",
          results/n, (results+signs)/n, (results+signs)/n+36)
    print("Coefficient traffic without reuse, MiB", pairs*8/2**20)
