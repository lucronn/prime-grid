"""Two sixth-root twists for the three saved inputs and a word-base search."""
from argparse import ArgumentParser
from ctypes import CDLL, c_char_p, c_int, c_size_t, c_void_p, create_string_buffer
from math import gcd
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import invert, mpz, powmod

from grid_affine_norm_chain import N, ROWS, parameters
from grid_affine_norm_witness import SURVIVORS, dyadic_target, target
from grid_affine_word_search import FIRST, LAST, T, base_parts, witness_table
from grid_record_shortbasis import GOLD, RADIX


def compile_transform(directory):
    source = Path(__file__).with_suffix(".cpp")
    path = Path(directory)/"norm.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-O3", "-fPIC", "-shared", str(source), "-o", str(path)], check=True)
    kernel = CDLL(str(path))
    kernel.packed_square.argtypes = [c_size_t, c_size_t, c_char_p, c_void_p]
    kernel.packed_square.restype = c_int
    kernel.word_step.argtypes = [c_size_t, c_int, c_int, c_void_p]
    kernel.word_step.restype = c_int
    return kernel


def evaluate(values, a):
    """Evaluate signed coefficients in a balanced tree."""
    terms = list(values)
    while len(terms) > 1:
        terms = [terms[i]+a*terms[i+1] for i in range(0, len(terms), 2)]
        if len(terms) > 1:
            a *= a
    return terms[0]


def check_length(length):
    assert 2 <= length <= 2**24 and length.bit_count() == 1
    assert (GOLD-1) % (6*length) == 0
    twist = pow(7, (GOLD-1)//(6*length), GOLD)
    assert pow(twist, 3*length, GOLD) == GOLD-1
    assert pow(twist, 2*length, GOLD) != 1
    eta = pow(twist, length, GOLD)
    assert (eta*eta-eta+1) % GOLD == 0


class Packed:
    """A residue in coefficients of 1,X,...,X^(2t-1) at X=a=2^s u."""

    def __init__(self, kernel, t, shift, u):
        assert t >= 2 and t.bit_count() == 1 and u > 0
        self.kernel = kernel
        self.t = t
        self.s = shift
        self.u = mpz(u)
        self.a = self.u << shift
        self.last = u.bit_length()+t.bit_length()+7
        assert 0 < self.last <= shift
        assert 84*t*u < 2**self.last and 7*(1 << self.last) < self.a*u
        # The bias is slightly above half the available range. Keep space on both sides.
        slots = (self.a.bit_length()+3+19)//20
        self.width = max(2, 1 << (slots-1).bit_length())
        check_length(2*t*self.width)
        assert 2*3*t*self.width*(RADIX//2)**2 < GOLD
        self.bias = ((mpz(1) << (20*self.width))-1)//(RADIX-1)*(RADIX//2)
        self.scale = mpz(1) << (shift+self.last)
        self.masks = [(mpz(1)<<amount)-1 for amount in (shift, self.last)]

    def start(self):
        high, low = divmod(7*self.scale, self.a)
        return [low, high]+[mpz(0)]*(2*self.t-2)

    def square(self, state):
        assert len(state) == 2*self.t and max(map(abs, state)) < 2*self.a
        size = 5*self.width//2
        data = b"".join((x+self.bias).to_bytes(size, "little") for x in state)
        stride = 2*size+8
        output = create_string_buffer(stride*2*self.t)
        if self.kernel.packed_square(self.t, self.width, data, output):
            raise ArithmeticError("Invalid transform size or allocation failure")
        view = memoryview(output)
        return [mpz.from_bytes(view[j:j+stride], "little", signed=True)
                for j in range(0, len(view), stride)]

    def reduce(self, state):
        # X^-1 = X^(t-1)-X^(2t-1). Fold the centered low pieces one slot down.
        for amount, mask in zip((self.s, self.last), self.masks, strict=True):
            half = (mask+1) >> 1
            high = []
            low = []
            for x in state:
                offset = x+half
                high.append(offset >> amount)
                low.append((self.u*((offset & mask)-half)) << (self.s-amount))
            state = [q+b for q, b in zip(high, low[1:]+[-low[0]], strict=True)]
            state[self.t-1] += low[0]
        assert max(map(abs, state)) < 2*self.a
        return state

    def step(self, state, bit):
        values = self.square(state)
        if bit:
            values = [7*z for z in values]
        return self.reduce(values)

    def power(self, exponent, n, verify=False):
        assert exponent >= 1
        state = self.start()
        ordinary = mpz(7)
        for bit in bin(exponent)[3:]:
            state = self.step(state, bit == "1")
            if verify:
                ordinary = (ordinary*ordinary*(7 if bit == "1" else 1)) % n
                assert (evaluate(state, self.a) - ordinary*self.scale) % n == 0
        return evaluate(self.reduce(state), self.a) % n


def word_step(kernel, state, base, multiplier):
    assert state.ndim == 1 and state.dtype == np.int32 and state.flags.c_contiguous
    assert state.flags.writeable and len(state) % 2 == 0
    if not 8 <= base <= LAST or not 1 <= multiplier <= 2**21:
        raise ValueError("Base or multiplier outside the native word range")
    status = kernel.word_step(len(state)//2, base, multiplier, state.ctypes.data)
    if status:
        raise ArithmeticError(f"Word square returned {status}")


def word_power(kernel, base, t, witness, exponent, n):
    """Binary exponentiation by a small witness in the word-base representation."""
    assert exponent >= 0
    state = np.zeros(2*t, dtype=np.int32)
    state[0] = 1
    for bit in bin(int(exponent))[2:]:
        word_step(kernel, state, base, witness if bit == "1" else 1)
    return evaluate(state.tolist(), mpz(base)) % n


def controls(kernel):
    rng = Random(2310)
    checked = 0
    for t in (2, 4, 16, 32, 128, 512, 1024):
        check_length(t)
        for a in (8, 9, 35, 912987, 1210784):
            y = mpz(a)**t
            n = y*y-y+1
            bound = (a+1)//2+3
            for g in (1, 7, 1 << 21):
                for values in ([bound]*(2*t), [-bound, bound]*t,
                               [rng.randint(-bound, bound) for _ in range(2*t)]):
                    state = np.array(values, dtype=np.int32)
                    before = evaluate(values, mpz(a))
                    word_step(kernel, state, a, g)
                    after = evaluate(state.tolist(), mpz(a))
                    assert (g*before*before-after) % n == 0 and np.abs(state).max() <= bound
                    checked += 1
    print("Word boundary and random squares", checked)

    # Exercise both primality outcomes, including all primes in the small witness replay.
    steps = primes = count = 0
    for degree, units in ((16, (1493, 9, 23)), (32, (415, 1087, 9)), (64, (1241, 9, 23))):
        dyadic = dyadic_target(degree)
        for u in units:
            calc = Packed(kernel, degree//2, 24, u)
            a = calc.a
            assert a % 7 == 2
            y = a**(degree//2)
            n = y*y-y+1
            exponent = (n-1)//(3*degree)
            result = calc.power(exponent, n, verify=True)
            assert result == powmod(7, exponent, n)
            e = target(degree, int(a % 21), dyadic)[1]
            passed = result == powmod(a, e, n)
            assert passed == (powmod(7, (n-1)//2, n) == n-1) == bool(fmpz(int(n)).is_probable_prime())
            steps += exponent.bit_length()-1
            primes += passed
            count += 1
    assert primes == 4
    print("Full checkpoint tests, primes, individually verified squares", count, primes, steps)
    # A coefficient almost at the top of the allowed range needs the extra bias guard.
    edge = Packed(kernel, 2, 54, 2**24-1)
    high = 2*edge.a-1
    assert edge.square([high, 0, 0, 0]) == [high**2, 0, 0, 0]
    for t in (2, 4, 8, 16, 32):
        for a in range(8, 42):
            y = mpz(a)**t
            n = y*y-y+1
            exponent = (n-1)//(2*a)
            g = rng.randrange(2, 32)
            assert word_power(kernel, a, t, g, exponent, n) == powmod(g, exponent, n)
    print("Word common powers", 5*34)


def word_certificates(kernel):
    t = 4
    bases = np.arange(8, 256)
    witnesses = witness_table(bases, t)
    certificates = extra = 0
    for b, g in zip(bases.tolist(), witnesses.tolist(), strict=True):
        y = b**t
        n = y*y-y+1
        exponent = (n-1)//(2*b)
        z = int(word_power(kernel, b, t, g, exponent, mpz(n)))
        assert z == pow(g, exponent, n)
        if pow(z, b, n) != n-1:
            assert not fmpz(n).is_prime()
            continue
        # Complete Pocklington on the known part B^t, using another witness as needed.
        for p in base_parts(b):
            if gcd(pow(z, 2*b//p, n)-1, n) == 1:
                continue
            for other in range(2, 128):
                value = int(word_power(kernel, b, t, other, (n-1)//p, mpz(n)))
                if pow(value, p, n) == 1 and gcd(value-1, n) == 1:
                    extra += 1
                    break
            else:
                raise AssertionError(f"Missing order {p} for B={b}")
        assert y*y > n and fmpz(n).is_prime()
        certificates += 1
    print("Word certificate inputs, primes, extra witnesses", len(bases), certificates, extra)


def plans():
    assert fmpz(GOLD).is_prime()
    check_length(T)
    check_length(2**24)
    limit = (LAST+1)//2+3
    assert 6*T*limit**2 < GOLD < 6*T*(limit+1)**2
    for degree, left, right, _ in ROWS:
        if degree not in SURVIVORS:
            continue
        shift, free, residue, begin, end = parameters(degree, left, right)
        attempts, check, _, _ = SURVIVORS[degree]
        rng = Random(2310)
        for _ in range(attempts):
            u = 14*rng.randrange(begin, end)+residue
        assert u % 1_000_000_007 == check and u.bit_length() == free+1
        yield degree, shift, u


def layout(kernel):
    for degree, shift, u in plans():
        plan = Packed(kernel, degree//2, shift, u)
        length = degree*plan.width
        assert length == 1 << 24
        squares = N - (degree.bit_length()-1) - 1
        traffic_days = 16*4*length*squares/(320e9*86400)
        print("Degree, block size, length, shifts, checkpoint squares, transform transfer days",
              degree, plan.width, length, shift, plan.last, squares, round(traffic_days, 5))


def reduced_timing(kernel):
    # Same three degree ratios, input mantissas reduced to the same transform span.
    for degree, _, u in plans():
        bits = 131_072//degree
        u = u >> (u.bit_length()-bits//3)
        u |= 1
        calc = Packed(kernel, degree//2, bits-bits//3, u)
        a = calc.a
        y = a**(degree//2)
        n = y*y-y+1
        vector = [mpz((i*65_537+2)*a//(degree*65_537)) for i in range(degree)]
        initial = evaluate(vector, a)*invert(calc.scale, n) % n
        samples = []
        for _ in range(5):
            old = initial
            started = process_time()
            for j in range(12):
                old = old*old*(1 if j % 2 else 7) % n
            direct = process_time()-started
            state = vector
            started = process_time()
            for j in range(12):
                state = calc.step(state, j % 2 == 0)
            packed = process_time()-started
            assert (old*calc.scale - evaluate(state, a)) % n == 0
            samples.append((direct, packed))
        direct, packed = map(median, zip(*samples))
        print("Reduced degree, bits, direct ms, packed ms per step, packed/direct",
              degree, n.bit_length(), round(direct*1000/12, 4),
              round(packed*1000/12, 4), round(packed/direct, 3))


def word_timing(kernel):
    rng = np.random.default_rng(2310)
    for t in (1024, 4096, 16384):
        y = mpz(FIRST)**t
        n = y*y-y+1
        half = FIRST//2
        vector = rng.integers(-half, half+1, 2*t, dtype=np.int32)
        initial = evaluate(vector.tolist(), mpz(FIRST)) % n
        samples = []
        for _ in range(5):
            old = initial
            started = process_time()
            for j in range(12):
                old = old*old*(1 if j % 2 else 7) % n
            direct = process_time()-started
            state = vector.copy()
            started = process_time()
            for j in range(12):
                word_step(kernel, state, FIRST, 1 if j % 2 else 7)
            elapsed = process_time()-started
            assert evaluate(state.tolist(), mpz(FIRST)) % n == old
            samples.append((direct, elapsed))
        direct, elapsed = map(median, zip(*samples))
        print("Word t, bits, direct ms, word ms per step, word/direct",
              t, n.bit_length(), round(direct*1000/12, 4),
              round(elapsed*1000/12, 4), round(elapsed/direct, 3))


def check_word_square(kernel, t):
    # Two constant halves represent -(B^t-1)^2/2 = B^t/2 modulo n.
    assert FIRST % 4 == 3
    state = np.full(2*t, FIRST//2, dtype=np.int32)
    state[t:] *= -1
    started = process_time()
    word_step(kernel, state, FIRST, 7)
    elapsed = process_time()-started
    # 7(B^t-1)/4 = 2(B^t-1) - (B^t-1)/4. Check each balanced digit.
    quarter = (FIRST+1)//4
    assert state[0] == quarter-2 and state[t] == 2
    assert (state[2:t:2] == quarter).all() and (state[1:t:2] == -quarter).all()
    assert not state[t+1:].any()
    print("Word square and carry, t, checked digits, CPU seconds", t, len(state), round(elapsed, 5))


def check_direct_square(t):
    # The word input is (y^2+1)/2 when reduced into [0,n). Build it outside the timer.
    y = mpz(FIRST)**t
    n = y*y-y+1
    v = (n+y)//2
    started = process_time()
    result = v*v*7 % n
    elapsed = process_time()-started
    assert result*4 == 7*(y-1)
    squares = ((n-1)//(2*FIRST)).bit_length()-1
    days = 16*4*t*squares/(320e9*86400)
    print("Direct GMP square, bits, CPU seconds, word power squares, transfer days",
          n.bit_length(), round(elapsed, 5), squares, round(days, 5))


def check_packed_square(plan):
    # Square h(1-X^t)(1+...+X^(t-1)). The first factor after h squares to -X^t.
    t = plan.t
    h = 2*plan.a//3
    values = [h]*t+[-h]*t
    started = process_time()
    result = plan.square(values)
    elapsed = process_time()-started
    unit = h*h
    top = -t*unit
    for i in range(t):
        assert result[i] == (t-1-i)*unit and result[i+t] == top
    print("Packed square, t, checked coefficients, CPU seconds", t, len(result), round(elapsed, 5))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="check one word step against GMP and one packed square at prize size")
    ctx.threads = 1
    ctx.prec = 192
    if not __debug__:
        raise SystemExit("Enable assertions for verification")
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        lib = compile_transform(temporary)
        controls(lib)
        word_certificates(lib)
        layout(lib)
        reduced_timing(lib)
        word_timing(lib)
        check_word_square(lib, 1024)
        check_packed_square(Packed(lib, 32, 24, 1241))
        if args.full:
            check_word_square(lib, T)
            check_direct_square(T)
            for degree, shift, u in plans():
                if degree == 2048:
                    check_packed_square(Packed(lib, degree//2, shift, u))
