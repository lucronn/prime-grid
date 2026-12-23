"""Two wrap moduli and one fused inverse transform for packed prime tests."""
from functools import cache
from itertools import product
from math import gcd, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_axis_mark import K, jump_exponent
from grid_axis_packed import DEPTH, choices, multiplier
from grid_axis_shortproof import GOLD, RADIX, digits, quarter_target, transform
from grid_axis_signed_gram import STEP_BOUND
from grid_axis_window import records
from grid_strip_holdout import small_primes


def centered(x, modulus):
    x %= modulus
    return x-modulus if 2*x > modulus else x


def signed_words(x, length):
    # digits resolves a tie at half the base toward the negative digit.
    # Using it on -abs(x) makes the next carry round toward zero.
    words = digits(-abs(x))
    if x > 0:
        words = [-word for word in words]
    assert len(words) <= length
    return words + [0]*(length-len(words))


@cache
def powers(base, count):
    values = [1]
    for _ in range(1, count):
        values.append(values[-1]*base % GOLD)
    return values


def mixed_transform(words, omega):
    """Use the existing radix-two code inside one optional odd-radix stage."""
    length = len(words)
    if length.bit_count() == 1:
        return transform(words, omega)
    width = length & -length
    radix = length//width
    assert radix in (3, 17)
    root = pow(omega, radix, GOLD)
    parts = [transform(words[r::radix], root) for r in range(radix)]
    weights = powers(omega, length)
    return [sum(part[k % width]*weights[k*r % length] for r, part in enumerate(parts)) % GOLD
            for k in range(length)]


class Plan:
    """Cyclic or negacyclic digit multiplication at one transform length."""

    def __init__(self, length, negative):
        assert (GOLD-1) % (2*length) == 0
        root = pow(7, (GOLD-1)//(2*length), GOLD)
        assert pow(root, length, GOLD) == GOLD-1
        for factor in (3, 17):
            if length % factor == 0:
                assert pow(root, 2*length//factor, GOLD) != 1
        self.length = length
        self.root = root*root % GOLD
        self.inverse = pow(self.root, -1, GOLD)
        twist = root if negative else 1
        self.twists = powers(twist, length)
        scale = pow(length, -1, GOLD)
        self.untwist = [scale*t % GOLD for t in powers(pow(twist, -1, GOLD), length)]

    def forward(self, x):
        words = signed_words(x, self.length)
        return mixed_transform([a*b % GOLD for a, b in zip(words, self.twists, strict=True)],
                               self.root)

    def back(self, spectrum):
        coeffs = mixed_transform(spectrum, self.inverse)
        value = 0
        for c, scale in zip(reversed(coeffs), reversed(self.untwist), strict=True):
            value = value*RADIX + centered(c*scale, GOLD)
        return value


class Fused:
    def __init__(self, n, length):
        self.n = n
        self.r = RADIX**length-1
        self.t = self.r+2
        assert self.r > 24*n
        if gcd(self.r, n) != 1:
            raise ValueError("Noninvertible wrap, check the two half-size factors")
        self.cyclic = Plan(length, False)
        self.negative = Plan(length, True)
        self.reciprocal = self.cyclic.forward(centered(pow(n, -1, self.r), self.r))
        self.modulus = self.negative.forward(n)

    def step(self, v, bit, *, check):
        assert abs(v) < 2*self.n
        fv = self.cyclic.forward(v)
        low = centered(self.cyclic.back([x*x % GOLD for x in fv]), self.r)
        fl = self.cyclic.forward(low)
        fm = [x*y % GOLD for x, y in zip(fl, self.reciprocal, strict=True)]
        m = centered(self.cyclic.back(fm), self.r)
        fv = self.negative.forward(v)
        fm = self.negative.forward(m)
        delta = [(x*x-y*z) % GOLD for x, y, z in zip(fv, fm, self.modulus, strict=True)]
        twice = centered(-self.negative.back(delta), self.t)
        assert twice % 2 == 0
        w = twice//2
        if check:
            assert low == centered(v*v, self.r)
            assert w*self.r == v*v-m*self.n
        result = 3*w if bit else w
        assert abs(result) < 2*self.n
        return result

    def power(self, exponent, *, check=True):
        value = centered(3*self.r, self.n)
        for bit in bin(exponent)[3:]:
            value = self.step(value, bit == "1", check=check)
        return value


def full_products(n, length, exponent):
    """Control using the same R and three padded, linear products."""
    plan = Plan(2*length, False)
    r = RADIX**length-1
    reciprocal = plan.forward(centered(pow(n, -1, r), r))
    modulus = plan.forward(n)
    v = centered(3*r, n)
    for bit in bin(exponent)[3:]:
        fv = plan.forward(v)
        z = plan.back([x*x % GOLD for x in fv])
        low = plan.forward(centered(z, r))
        m = centered(plan.back([x*y % GOLD for x, y in zip(low, reciprocal, strict=True)]), r)
        fm = plan.forward(m)
        mn = plan.back([x*y % GOLD for x, y in zip(fm, modulus, strict=True)])
        v, remainder = divmod(z-mn, r)
        assert not remainder
        if bit == "1":
            v *= 3
    return v


def short_products(n, k, length, exponent):
    """Earlier cyclic correction with equally precomputed constant spectra."""
    b = 1 << k
    h = (n-1)//b
    assert n == 1+b*h and 3*n < b**3
    square = Plan(2*length, False)
    low = Plan(3*length//2, False)
    wrap = Plan(length, False)
    r = RADIX**length-1
    rotation = pow(b*b, -1, r)
    fd = low.forward((h-b*h*h) % (b*b))
    fh = wrap.forward(h)
    v = 3*b**3 % n
    for bit in bin(exponent)[3:]:
        fv = square.forward(v)
        z = square.back([x*x % GOLD for x in fv])
        if bit == "1":
            z *= 3
        q, a = divmod(z, b)
        fl = low.forward(z % (b*b))
        c = (q-low.back([x*y % GOLD for x, y in zip(fl, fd, strict=True)])) % (b*b)
        fm = wrap.forward(a+b*c)
        correction = wrap.back([x*y % GOLD for x, y in zip(fm, fh, strict=True)])
        v = centered((q-c-correction)*rotation, r)
    return v


def boundaries():
    rng = Random(2310)
    checks = 0
    for length in (2, 4, 8, 16, 17, 32, 34):
        r = RADIX**length-1
        for value in (0, 1, r//2, (r//2)-1, RADIX//2, r//(RADIX-1)*(RADIX//2-1)):
            for x in (-value, value):
                terms = signed_words(x, length)
                assert sum(t*RADIX**i for i, t in enumerate(terms)) == x
                assert max(map(abs, terms)) <= RADIX//2
        n = r//24
        while gcd(n, r) > 1 or n % 2 == 0:
            n -= 1
        fused = Fused(n, length)
        values = [0, 1, -1, n, -n, 2*n-1, 1-2*n]
        values.extend(rng.randrange(1-2*n, 2*n) for _ in range(20))
        for value in values:
            for bit in (0, 1):
                answer = fused.step(value, bit, check=True)
                assert (answer*r - (1+2*bit)*value*value) % n == 0
                checks += 1
    print("Boundary and random signed updates", checks)
    # An insufficient guard region can break the magnitude invariant.
    n, v, r = 50_177, 100_349, RADIX-1
    assert fmpz(n).is_prime() and 12*n < r < 24*n and v < 2*n
    m = centered(v*v*pow(n, -1, r), r)
    assert 3*((v*v-m*n)//r) == 101_847 > 2*n
    n = 1 + (67**2 << 8)
    assert RADIX+1 < n and gcd(n, RADIX**2-1) == 5 and not fmpz(n).is_prime()


def complete_chains():
    f = prod(p for p in small_primes(211) if p % 4 == 1)
    weights = choices(4, 5)
    steps = primes = tested = discarded = 0
    for k in (160, 188, 216, 256):
        exponent = int(jump_exponent(f, k, 5, weights))//2
        for index in range(16):
            y = int(f*multiplier(index, 5, weights)) << (k//2)
            n = y*y + 1
            h = (n-1) >> k
            assert (h % (1 << k)) > (h >> k)+1
            truth = bool(fmpz(n).is_prime())
            length = 34 if k == 188 else 32
            if gcd(n, RADIX**length-1) != 1:
                assert not truth
                discarded += 1
                continue
            # Include all primes plus the entire k=216 control grid.
            if not truth and index > 0 and k != 216:
                continue
            fused = Fused(n, length)
            answer = fused.power(exponent)
            assert answer % n == pow(3, exponent, n)*fused.r % n
            assert ((answer-quarter_target(y)*fused.r) % n == 0) == truth
            primes += truth
            steps += exponent.bit_length()-1
            tested += 1
    print("Complete chains, prime results, checked steps, wrap exclusions", tested, primes,
          steps, discarded)


def scaled_timing():
    k = 200
    y = ((1 << 188) + 55) << (k//2)
    n = y*y+1
    exponent = (n-1)//4
    assert fmpz(n).is_prime()
    length = 32
    r = RADIX**length-1
    methods = (
        ("full", lambda: full_products(n, length, exponent), r),
        ("short", lambda: short_products(n, k, length, exponent), 1 << (3*k)),
        ("fused", lambda: Fused(n, length).power(exponent, check=False), r),
        ("GMP", lambda: powmod(mpz(3), exponent, n), 1),
    )
    timings = {name: [] for name, _, _ in methods}
    for shift in range(len(methods)):
        for name, evaluate, scale in methods[shift:] + methods[:shift]:
            start = process_time()
            value = evaluate()
            timings[name].append((process_time()-start)*1000)
            assert value % n == quarter_target(y)*scale % n
    print("Label bits, four rotating runs, median ms", n.bit_length(),
          {name: round(median(times), 5) for name, times in timings.items()})


def layout():
    first, last = 332_192_811, 340_581_418
    assert last-first == (1 << DEPTH)-1
    assert fmpz(GOLD).is_prime() and RADIX == 1 << 20
    small, large = 1 << 24, 17 << 20
    split = 20*small-5-first+1
    holes = records()[:, 1]
    short_count = split-sum(int(i) < split for i in holes)
    long_count = (1 << DEPTH)-len(holes)-short_count
    print("Short prefix before exclusions, short and long survivors", split, short_count, long_count)
    steps = 340_589_451
    traffic = 0
    for length, count in ((small, short_count), (large, long_count)):
        d = 20*length
        largest = first+split-1 if length == small else last
        assert first > d//2+1 and largest+5 <= d
        assert (GOLD-1) % (2*length) == 0
        psi = pow(7, (GOLD-1)//(2*length), GOLD)
        assert pow(psi, length, GOLD) == GOLD-1
        if length == large:
            assert pow(psi, 2*length//17, GOLD) != 1
        # n has one nonzero low digit and then zeros up to the k-bit shift.
        terms = 2*length-K//20+1
        assert 2*terms*(RADIX//2)**2 < GOLD
        previous = 2*(3*length + (24 << 20))
        slots = 7*length
        seconds = slots*16*steps/320_000_000_000
        traffic += count*seconds
        print("Length, coefficient terms, forward+inverse slots, previous slots, days",
              length, terms, slots, previous, seconds/86400)
    print("All survivors in T4-years at one read and write per transform", traffic/(365*86400))


def pooled_capacity():
    """Enumerate the transform sizes a single shared power can afford in the model."""
    steps = 340_589_452
    yearly_bytes = 320_000_000_000*365*86400
    factors = (3, 5, 17, 257, 65537)
    assert 2**32*prod(factors) == GOLD-1 and all(fmpz(p).is_prime() for p in factors)
    lengths = sorted(prod(group) << i for i in range(32)
                     for group in product(*[(1, p) for p in factors]))
    assert len(lengths) == len(set(lengths)) == 1024
    fits = []
    for length in lengths:
        # At b >= 33 even a single worst-case balanced term exceeds the limit.
        bits = max(b for b in range(1, 33) if length << (2*b-1) < GOLD)
        traffic = 7*length*16*steps
        if traffic <= yearly_bytes:
            fits.append((bits*length, length, bits))
    capacity, best, digit = max(fits)
    assert (capacity, best, digit) == (4_547_612_430, 252_645_135, 18)
    next_size = lengths[len(fits)]
    assert next_size == 267_386_880
    # The two determinant bounds apply to every larger support as well.
    m = 9
    compulsory = 2*sum((j-1)*(2*m+1-2*j) for j in range(1, m+1))
    positive = 2*m*332_192_810 - m*8050 - (2*m*m-m)*8_396_658 + compulsory - 3
    m = 11
    assert 3*STEP_BOUND/(1-STEP_BOUND)**2 < 1/2
    degrees = sum(2*i for i in range(2, m+2)) + sum(2*i-1 for i in range(3, m+3))
    signed = m*(332_192_810+332_184_760) - degrees*8_396_658 - 2*m
    assert positive == 4_694_709_861 and signed == 4_629_619_346
    assert min(positive, signed) > capacity
    print("One-year maximum bits, length and digit width", capacity, best, digit)
    print("18 positive and 22 signed log2 floors, next length and years",
          positive, signed, next_size, 7*next_size*16*steps/yearly_bytes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    layout()
    pooled_capacity()
    boundaries()
    scaled_timing()
    complete_chains()
    print("Single-thread CPU seconds", process_time()-started)
