"""Replay a packed, twisted transform for n = 1 + u*v*2^m."""
from functools import cache
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz


P = (1 << 61) - 1
Q = (1 << 61) - 5 * (1 << 28) - 1
CRT = P * Q
P_INV_Q = pow(P, -1, Q)
V0 = 402653185
PRIZE_M = 332192810
PRIZE_LENGTH = 1 << 24
PADDED_PRIME = (1 << 64) - (1 << 32) + 1


def mul(a, b, p):
    """Multiplication in F_p[i], i^2 = -1."""
    x, y = a
    u, v = b
    return (x * u - y * v) % p, (x * v + y * u) % p


def conjugate(a, p):
    return a[0], -a[1] % p


def power(a, n, p):
    result = (1, 0)
    while n:
        if n & 1:
            result = mul(result, a, p)
        a = mul(a, a, p)
        n >>= 1
    return result


@cache
def generator(length, p):
    assert (p + 1) % length == 0
    for k in range(1, 100):
        root = power((k, 1), (p * p - 1) // length, p)
        if power(root, length // 2, p) == (p - 1, 0):
            return root
    raise ArithmeticError("No root found")


@cache
def signed_root(value, length, p):
    """Return r, s with r^length = (-1)^s value, r in the base field."""
    assert value % p
    sign = int(pow(value, (p - 1) // 2, p) != 1)
    square = -value if sign else value
    root = pow(square, pow(length, -1, (p - 1) // 2), p)
    assert pow(root, length, p) == square % p
    return root, sign


@cache
def factors(m, length, p, u, v):
    global_root, phase = signed_root(-pow(2, -m, p), length, p)
    row, row_phase = signed_root(pow(u, -1, p), length, p)
    col, col_phase = signed_root(pow(v, -1, p), length, p)
    r = global_root * row * col % p
    negative = phase ^ row_phase ^ col_phase
    assert pow(r, length, p) * u * v * pow(2, m, p) % p == (1 if negative else p - 1)
    return r, negative


@cache
def progression(base, size, p):
    values = [(1, 0)]
    for _ in range(size - 1):
        values.append(mul(values[-1], base, p))
    return values


def transform(values, root, p):
    """Radix two, with all roots shared between grid labels."""
    size = len(values)
    if size == 1:
        return values
    half = size // 2
    child_root = mul(root, root, p)
    even = transform(values[::2], child_root, p)
    odd = transform(values[1::2], child_root, p)
    for i, twiddle in enumerate(progression(root, half, p)):
        a, b = even[i]
        c, d = mul(odd[i], twiddle, p)
        even[i] = (a + c) % p, (b + d) % p
        odd[i] = (a - c) % p, (b - d) % p
    return even + odd


def square(digits, negative, p):
    """Square modulo z^L - (-1)^negative using one packed transform pair."""
    length = len(digits)
    half = length // 2
    root = generator(length, p)
    omega = mul(root, root, p)
    twist = root if negative else (1, 0)
    weights = progression(twist, half, p)
    packed = [mul((digits[2*j], digits[2*j+1]), w, p) for j, w in enumerate(weights)]
    spectrum = transform(packed, omega, p)
    squared = []
    for k, wk in enumerate(progression(omega, half, p)):
        # At z = twist * omega^k unpack E(z) + i O(z) by conjugacy.
        a, b = spectrum[k]
        c, d = conjugate(spectrum[(-k-negative) % half], p)
        twice_even = (a + c) % p, (b + d) % p
        twice_odd = (b - d) % p, (c - a) % p
        x, y = mul(twice_even, twice_even, p)
        z = mul(twist, wk, p)
        r, s = mul(z, mul(twice_odd, twice_odd, p), p)
        t, u = mul(twice_even, twice_odd, p)
        squared.append(((x + r - 2*u) % p, (y + s + 2*t) % p))
    back = transform(squared, conjugate(omega, p), p)
    scale = pow(4 * half, -1, p)
    output = []
    for pair, weight in zip(back, weights):
        real, imag = mul(pair, conjugate(weight, p), p)
        output.extend((real * scale % p, imag * scale % p))
    return output


@cache
def scalar_progression(root, size):
    weights = [1]
    for _ in range(size - 1):
        weights.append(weights[-1] * root % PADDED_PRIME)
    return weights


def scalar_transform(values, root):
    size = len(values)
    if size == 1:
        return values
    half = size // 2
    child = root * root % PADDED_PRIME
    even = scalar_transform(values[::2], child)
    odd = scalar_transform(values[1::2], child)
    for i, twiddle in enumerate(scalar_progression(root, half)):
        a = even[i]
        b = odd[i] * twiddle % PADDED_PRIME
        even[i] = (a + b) % PADDED_PRIME
        odd[i] = (a - b) % PADDED_PRIME
    return even + odd


def padded_layout(bits):
    # No limb can exceed 32 bits, even for a single coefficient.
    length = 1 << ((bits + 31) // 32 - 1).bit_length()
    while True:
        width = (bits + length - 1) // length
        if length * ((1 << width) - 1)**2 < PADDED_PRIME:
            return length, width
        length *= 2


class Padded:
    """One prime, no twist. Square the entire m + bits(h) state."""
    def __init__(self, plan):
        self.plan = plan
        self.length, self.width = padded_layout(plan.n.bit_length())
        self.digit_mask = (1 << self.width) - 1
        self.root = pow(7, (PADDED_PRIME - 1) // (2*self.length), PADDED_PRIME)
        assert pow(self.root, self.length, PADDED_PRIME) == PADDED_PRIME - 1
        self.inverse = pow(self.root, -1, PADDED_PRIME)
        self.scale = pow(2*self.length, -1, PADDED_PRIME)

    def step(self, state):
        digits = [state >> (i*self.width) & self.digit_mask for i in range(self.length)]
        values = scalar_transform(digits + [0]*self.length, self.root)
        back = scalar_transform([v*v % PADDED_PRIME for v in values], self.inverse)
        product = sum((v*self.scale % PADDED_PRIME) << (i*self.width)
                      for i, v in enumerate(back))
        folded = self.plan.h * (product & self.plan.mask) - (product >> self.plan.m)
        return self.plan.normalize(folded)


class Fold:
    def __init__(self, m, length, u, v):
        assert 4 <= length <= m and length & (length - 1) == 0
        self.m = m
        self.h = u * v
        self.n = 1 + (self.h << m)
        self.mask = (1 << m) - 1
        self.exponents = [(m*i + length - 1) // length for i in range(length + 1)]
        self.fields = []
        for p in P, Q:
            root, negative = factors(m, length, p, u, v)
            weights = [pow(2, e, p) * pow(root, i, p) % p
                       for i, e in enumerate(self.exponents[:-1])]
            inverse = [self.h * pow(w, -1, p) % p for w in weights]
            self.fields.append((p, negative, weights, inverse))
        width = self.exponents[1]
        self.bound = 2 * self.h * length * (1 << (2 * width))
        assert self.bound < CRT // 2
        assert 3 * (2 * length * (1 << (2*width)) + 2 + self.h) + 1 < self.n

    def step(self, state, multiplier=1):
        assert 0 <= state < self.n and multiplier in (1, 3)
        top = state >> self.m
        a = state & self.mask
        digits = [(a >> lo) & ((1 << (hi - lo)) - 1)
                  for lo, hi in zip(self.exponents, self.exponents[1:])]
        residues = []
        for p, negative, weights, inverse in self.fields:
            weighted = [d * w % p for d, w in zip(digits, weights)]
            raw = square(weighted, negative, p)
            residues.append([d * w % p for d, w in zip(raw, inverse)])
        total = 0
        for low, high, e in zip(*residues, self.exponents):
            coefficient = low + P * ((high - low) * P_INV_Q % Q)
            if coefficient > CRT // 2:
                coefficient -= CRT
            assert abs(coefficient) < self.bound
            total += coefficient << e
        total -= 2*top*a + ((top*top) << self.m)
        return self.normalize(total * multiplier)

    def normalize(self, total):
        q, upper = divmod(total >> self.m, self.h)
        output = (total & self.mask) - q + (upper << self.m)
        if output < 0:
            output += self.n
        elif output >= self.n:
            output -= self.n
        assert 0 <= output < self.n
        return output


def label(x, y):
    return 1 + 6*x, V0 + 6*y


def check_layout():
    length = PRIZE_LENGTH
    width = (PRIZE_M + length - 1) // length
    u_max, v_max = label(1023, 1023)
    bound = 2 * u_max * v_max * length * (1 << (2 * width))
    assert bound < CRT // 2
    print("Prize layout, limb bits, bound bits, CRT bits:", width, bound.bit_length(), CRT.bit_length())
    assert fmpz(PADDED_PRIME).is_prime()
    assert padded_layout(PRIZE_M + (u_max * v_max).bit_length()) == (length, width)
    assert pow(7, (PADDED_PRIME - 1) // 2, PADDED_PRIME) == PADDED_PRIME - 1
    for p in P, Q:
        assert fmpz(p).is_prime()
        root = generator(length, p)
        assert power(root, length, p) == (1, 0)
        rows = [factors(PRIZE_M, length, p, *label(x, 0))[1] for x in range(1024)]
        cols = [factors(PRIZE_M, length, p, *label(0, y))[1] ^ rows[0] for y in range(1024)]
        neg = sum(rows) * (1024 - sum(cols)) + (1024 - sum(rows)) * sum(cols)
        print("Field, cyclic, negacyclic:", p, 1024**2 - neg, neg)


def check_proth():
    m = 64
    steps = primes = 0
    for x in range(16):
        for y in range(16):
            plan = Fold(m, 4, *label(x, y))
            state = plan.n - (1 << m)  # h^{-1}
            direct = 1
            bits = bin(plan.h)[2:] + "0"*(m - 1)
            for bit in bits:
                multiplier = 3 if bit == "1" else 1
                state = plan.step(state, multiplier)
                direct = multiplier * direct * direct % plan.n
                assert plan.h * state % plan.n == direct
                steps += 1
            assert direct == pow(3, plan.h << (m - 1), plan.n)
            passed = state == 1 << m
            assert passed == bool(fmpz(plan.n).is_prime())
            primes += passed
    print("Complete labels, steps, primes:", 16**2, steps, primes)


def check_edges():
    rng = Random(20261218)
    count = 0
    signs = set()
    for m, length in [(126, 8), (254, 8), (510, 16), (1022, 32), (2034, 64)]:
        for x in (0, 13, 1023):
            for y in (0, 12, 1023):
                plan = Fold(m, length, *label(x, y))
                signs.add(tuple(field[1] for field in plan.fields))
                for a in (0, 1, 2**m - 1, 2**m, plan.n-2, plan.n-1, rng.randrange(plan.n)):
                    for b in (1, 3):
                        assert plan.step(a, b) == b * plan.h * a * a % plan.n
                        count += 1
    assert len(signs) == 4
    print("Boundary/random checks, phase pairs:", count, len(signs))


def timing():
    rng = Random(42)
    for m, length in [(2034, 64), (8154, 256), (32758, 1024),
                      (1274, 64), (5098, 256), (20474, 1024)]:
        plan = Fold(m, length, *label(1023, 1023))
        padded = Padded(plan)
        start = rng.randrange(plan.n)
        f_n = fmpz(plan.n)
        f_h = fmpz(plan.h)
        packed, baseline, ordinary = [], [], []
        for _ in range(5):
            state = start
            other = start
            ref = fmpz(start)
            tick = process_time()
            for _ in range(5):
                state = plan.step(state)
            packed.append((process_time() - tick) / 5)
            tick = process_time()
            for _ in range(5):
                other = padded.step(other)
            baseline.append((process_time() - tick) / 5)
            tick = process_time()
            for _ in range(5):
                ref = (ref * ref * f_h) % f_n
            ordinary.append((process_time() - tick) / 5)
            assert state == other == ref
        print(f"m={m} packed length {length//2}x2 {1e6*median(packed):.1f} us, "
              f"padded length {2*padded.length} {1e6*median(baseline):.1f} us, "
              f"native FLINT {1e6*median(ordinary):.2f} us")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    check_layout()
    check_proth()
    check_edges()
    timing()
