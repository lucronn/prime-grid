"""A common length for variable powers of two in Proth candidates."""
from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_size_t, c_void_p
from math import exp, expm1, isqrt, lcm, log, log1p, prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd, mpz, powmod

from grid_affine_word_search import FIELD, FIRST
from grid_strip_holdout import small_primes


SIZE = 1 << 24
STEP = 16
COUNT = SIZE//(2*STEP)
LIMIT = 1 << 18
EXTENDED = 1 << 23
MAX_BASE = 1_048_568
ROOT_TWO = 4_882_691_093_261_110_209
YEAR = 365.25*86400
RATE = 320e9


def bases():
    for h in range(10, 20):
        for u in range(3, 1024, 2):
            b = u << h
            if not FIRST <= b <= MAX_BASE or u % 3 == 0:
                continue
            if all(u % (p*p) for p in small_primes(isqrt(u))):
                assert u < 2**h and gcd(u, 6) == 1
                yield b


def check_parameters(rows):
    assert len(rows) == len(set(rows)) == 81
    assert fmpz(FIELD).is_prime() and pow(ROOT_TWO, SIZE, FIELD) == 2
    assert pow(7, (FIELD-1)//2, FIELD) == FIELD-1
    assert 4*SIZE*(MAX_BASE//2+3)**2 < FIELD <= 4*SIZE*(MAX_BASE//2+4)**2
    assert min(rows) == 913408 and max(rows) == 1046528
    logs = [(SIZE*arb(b).log()+s*arb(2).log())/arb(10).log()
            for b, s in ((min(rows), STEP), (max(rows), COUNT*STEP))]
    for x in logs:
        assert x > 100_000_000 and x.floor() == (x+arb(2)**-100).floor()
    print("Bases, shifts, total, digit range", len(rows), COUNT, len(rows)*COUNT,
          *(int(x.floor().unique_fmpz())+1 for x in logs))


def screen(rows):
    """Trial division along each row by a complete period for every eligible prime."""
    flags = np.ones((len(rows), COUNT), dtype=bool)
    periods = primes = strikes = 0
    prev = 1
    for bits in (12, 14, 16, 18):
        for p in small_primes(1 << bits):
            if p <= prev or p % 64 != 1:
                continue
            primes += 1
            period = (p-1)//32
            assert pow(2, 16*period, p) == 1
            periods += period
            powers = np.empty(period, dtype=np.int64)
            power = 1
            for i in range(period):
                power = (power << STEP) % p
                powers[i] = power
            for b, active in zip(rows, flags, strict=True):
                residues = powers*pow(b, SIZE, p) % p
                for i in np.flatnonzero(residues == p-1).tolist():
                    assert (pow(2, STEP*(i+1), p)*pow(b, SIZE, p)+1) % p == 0
                    active[i::period] = False
                    strikes += 1
        prev = 1 << bits
        print("Bits, primes, summed periods, first-period strikes, survivors",
              bits, primes, periods, strikes, int(flags.sum()))
    return flags


def strike_plans(primes):
    """Return the possible column class and recurrence for each eligible trial prime."""
    for p in primes:
        if p % 128 != 1:
            continue
        odd = (p-1)//((p-1) & -(p-1))
        power = pow(2, 32*odd, p)
        if power == 1:
            continue
        j0 = 1
        while power != p-1:
            power = power*power % p
            j0 *= 2
            assert j0 < p and power != 1
        first = pow(2, 32*j0, p)
        assert pow(first, odd, p) == p-1
        yield p, odd, j0, p-first, first*first % p


def batch_screen(lib, rows, control):
    assert pow(2, STEP, 65537) == 65536
    assert all(pow(b, SIZE, 65537) == 1 for b in rows)
    flags = np.ones_like(control)
    flags[:, ::2] = False
    bases_array = np.array(rows, dtype=np.int32)
    all_primes = list(small_primes(EXTENDED))
    plans = list(strike_plans(all_primes))
    previous = 0
    start = process_time()
    for cutoff in (LIMIT, 1 << 20, 1 << 22, EXTENDED):
        band = np.array([plan for plan in plans if previous < plan[0] <= cutoff],
                        dtype=np.int32)
        result = lib.strike_rows(bases_array.ctypes.data, len(rows), COUNT,
                                 band.ctypes.data, len(band), flags.ctypes.data)
        assert result == 0
        if cutoff == LIMIT:
            assert np.array_equal(flags, control)
        print("Batch cutoff, active primes in band, iterations, survivors",
              cutoff, len(band), int(band[:, 1].sum()), int(flags.sum()))
        previous = cutoff
    print("Batch native loop and counts CPU seconds", round(process_time()-start, 4))
    expected_ratio = exp(sum(log1p(-1/p) for p in all_primes if p > LIMIT))
    print("New band observed survival, generic prediction, ratio",
          flags.sum()/control.sum(), expected_ratio, flags.sum()/control.sum()/expected_ratio)
    return flags, all_primes


def independent(rows, flags, primes):
    """Sampled direct division, without the 2-adic selection or column recurrence."""
    trial = np.array([p for p in primes if p % 64 == 1], dtype=np.int64)
    assert trial.max()**2 < 1 << 63
    rng = Random(2310)
    checked = survived = 0
    for b, active in zip(rows, flags, strict=True):
        value = b % trial
        for _ in range(24):
            value = value*value % trial
        for j in (1, COUNT, *rng.sample(range(2, COUNT), 4)):
            two = np.ones_like(trial)
            for bit in bin(STEP*j)[2:]:
                two = two*two % trial
                if bit == "1":
                    two *= 2
            survives = not ((value*two+1) % trial == 0).any()
            assert survives == bool(active[j-1])
            checked += 1
            survived += survives
    print("Independent direct division checks, survivors", checked, survived)


def floor_bits(base):
    return int((SIZE*arb(base).log()/arb(2).log()).floor().unique_fmpz())


def extra_depth(rows, flags):
    """Carry the sparse columns with automatic extra depth all the way through 2^32."""
    factors = np.ones(COUNT)
    for g in range(1, COUNT.bit_length()):
        stride = 1 << (g+6)
        p = stride+1
        while not fmpz(p).is_prime():
            p += stride
        if p <= EXTENDED:
            continue
        indices = range(1 << g, COUNT+1, 2 << g)
        assert flags[:, (1 << g)-1::2 << g].all()
        factors[(1 << g)-1::2 << g] = 32/23
        excluded = 0
        for divisor in range(p, 1 << 32, stride):
            if not fmpz(divisor).is_prime():
                continue
            powers = [pow(b, SIZE, divisor) for b in rows]
            for j in indices:
                two = pow(2, STEP*j, divisor)
                for r, value in enumerate(powers):
                    if flags[r, j-1] and (value*two+1) % divisor == 0:
                        flags[r, j-1] = False
                        excluded += 1
        print("Shift index valuation, first possible prime, tested, excluded",
              g, p, len(rows)*len(indices), excluded)
    assert flags[:, -1].sum() == 65 and flags.sum() == 8_924_558
    print("Final candidates", int(flags.sum()))
    return factors


def check_survival(control, primes):
    """Predict survival in each new prime band from the incoming column populations."""
    bands = (
        (1, [p for p in primes if p > LIMIT and p % 64 == 1]),
        (15, [p for p in range(EXTENDED+1, 1 << 32, 1 << 20) if fmpz(p).is_prime()]),
    )
    for first, trial in bands:
        population = 0
        expected = 0.
        for g in range(first, COUNT.bit_length()):
            count = int(control[:, (1 << g)-1::2 << g].sum())
            survival = 1.
            for p in trial:
                roots = int(gcd(p-1, SIZE))
                c = (p-1)//roots
                if pow(2, (STEP << g)*c, p) == pow(-1, c, p):
                    survival *= 1-roots/p
            population += count
            expected += count*survival
        # All columns with g >= 15 pass the first band automatically.
        print("First valuation, incoming cells, predicted survival", first, population,
              expected/population)


def projections(rows, flags, primes, adjustment):
    # The local model assumes generic prime density beyond the actual cutoff.
    factor = exp(-sum(log1p(-1/p) for p in primes))
    expected = exposure = premium = peak = regular = 0.
    # Verify the crossing found by sorting, without storing every score again.
    boundary_base, boundary_k = 1_034_240, 251_554
    cutoff = factor/(SIZE*log(boundary_base)+STEP*boundary_k*log(2))
    higher_count = tied_count = 0
    higher_exposure = 0.
    squares = 2**32
    for b, active in zip(rows, flags, strict=True):
        positions = np.flatnonzero(active)+1
        squares = min(squares, floor_bits(b)+STEP*int(positions[0])-1)
        logs = SIZE*log(b)+positions*(STEP*log(2))
        raw = factor/logs
        rate = raw*adjustment[positions-1]
        higher = rate > cutoff
        higher_count += int(higher.sum())
        tied_count += int((rate == cutoff).sum())
        higher_exposure -= float(np.log1p(-rate[higher]).sum())
        expected += float(rate.sum())
        exposure -= float(np.log1p(-rate).sum())
        premium += float((np.log1p(-raw)-np.log1p(-rate)).sum())
        regular = max(regular, float(raw.max()))
        peak = max(peak, float(rate.max()))
    print("Density multiplier, expected, independent chance, ignoring extra depth, peak",
          factor, expected, -expm1(-exposure), -expm1(-exposure+premium), peak)
    # Grant the entire advantage of the rare columns and the best ordinary rate to all.
    seconds = 2*16*SIZE*squares/RATE
    through_boundary = higher_exposure-log1p(-cutoff)
    assert tied_count == 1 and higher_exposure < log(2) <= through_boundary
    print("Ranked tests for half, chances before and after, shortest transfer years",
          higher_count+1, -expm1(-higher_exposure), -expm1(-through_boundary),
          (higher_count+1)*seconds/YEAR)
    tests = YEAR//seconds
    half = int((log(2)-premium)/(-log1p(-regular)))+1
    print("Best-case squares, transfer days, tests/year, chance/year, "
          "tests for half, device-years", squares, seconds/86400, int(tests),
          -expm1(tests*log1p(-peak)), half, half*seconds/YEAR)
    # Grant a free initial 3^(u^D) for every row.
    tail = 10*SIZE+2*STEP-1
    print("Free common initial power, tail-only device-years",
          half*2*16*SIZE*tail/(RATE*YEAR))
    return half, squares


def common_power(rows, flags, half, minimum):
    """Bit costs of one shared exponent and arbitrary batches of common multiples."""
    assert not flags[:, ::2].any()
    individual = 0
    row_squares = 0
    max_shift = 0
    for b, active in zip(rows, flags, strict=True):
        positions = np.flatnonzero(active)+1
        initial = floor_bits(b)-1
        individual += initial*len(positions)+STEP*int(positions.sum())
        end = STEP*int(positions[-1])
        row_squares += initial+end
        max_shift = max(max_shift, SIZE*((b & -b).bit_length()-1)+end)
    assert max_shift == 17*SIZE+STEP*COUNT
    shared = floor_bits(lcm(*rows))+STEP*COUNT-1
    print("Separate, per-row, global squarings, nominal ratio",
          individual, row_squares, shared, individual/shared)
    # If a prime power divides r entries in one row, it divides at least r-1
    # factors of prod(2^(32j)-1) via the gaps to its first occurrence.
    span = COUNT//2
    loss = 32*span*(span-1)//2
    capacity = 8*RATE*YEAR
    total_bits = individual+int(flags.sum())-len(rows)*loss
    shared_bits = total_bits//len(rows)
    subset_bits = half*(minimum+1)//len(rows)-loss
    print("Per-row aggregate LCM bits, global lower bound bits, full dense years",
          total_bits, shared_bits, shared_bits*shared/capacity)
    print("Half-target LCM bits, mixed dense years, row-only dense years",
          subset_bits, subset_bits*minimum/capacity, subset_bits*len(rows)*minimum/capacity)


def reduced_batch():
    bases = (40, 56, 176, 208)
    total = primes = passes = 0
    for size in (8, 16, 32, 64):
        exponents = []
        for b in bases:
            row = [b**size << (s-1) for s in range(2, size//2+1, 2)]
            moduli = [2*e+1 for e in row]
            overlap = prod(4**j-1 for j in range(1, len(row)))
            assert (overlap*lcm(*moduli)) % prod(moduli) == 0
            exponents.extend(row)
        common = lcm(*exponents)
        assert common == lcm(*bases)**size << (size//2-1)
        moduli = [2*e+1 for e in exponents]
        modulus = mpz(lcm(*moduli))
        separate_times = []
        combined_times = []
        for _ in range(5):
            started = process_time()
            direct_values = [powmod(3, e, n) for e, n in zip(exponents, moduli, strict=True)]
            separate_times.append(process_time()-started)
            started = process_time()
            residue = powmod(3, common, modulus)
            combined_times.append(process_time()-started)
        separate = median(separate_times)
        combined = median(combined_times)
        print("Batch size, modulus bits, separate and common CPU ms, common/separate",
              len(moduli), modulus.bit_length(), round(1000*separate, 5),
              round(1000*combined, 5), round(combined/separate, 2))
        divisors = {sign: gcd(residue-sign, modulus) for sign in (-1, 1)}
        for e, n, direct in zip(exponents, moduli, direct_values, strict=True):
            sign = -1 if (common//e) & 1 else 1
            passed = divisors[sign] % n == 0
            assert passed == (powmod(direct, common//e, n) == sign % n)
            prime = bool(fmpz(n).is_prime())
            assert prime == (direct == n-1) and (passed or not prime)
            total += 1
            primes += prime
            passes += passed
    assert (total, primes, passes) == (120, 2, 2)
    print("Common exponent checks, independent primes, passes", total, primes, passes)
    # A composite can pass the shared sign check and fail the individual Proth test.
    e = 2*56**4
    n = 2*e+1
    common = 2*lcm(56, 40, 176, 928)**4
    assert n == 5*61*101*1277 and common % (2*e) == 0
    assert pow(3, common, n) == 1 and pow(3, e, n) == 33_099_341


def compile_square(directory):
    source = Path(__file__).with_suffix(".cpp")
    path = Path(directory)/"shifts.so"
    run(["rtk", "proxy", "clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror",
         "-O3", "-fPIC", "-shared", str(source), "-o", str(path)], check=True)
    lib = CDLL(str(path))
    lib.shift_square.argtypes = [c_size_t, c_int, c_size_t, c_int, c_void_p]
    lib.shift_square.restype = c_int
    lib.strike_rows.argtypes = [c_void_p, c_size_t, c_size_t, c_void_p, c_size_t, c_void_p]
    lib.strike_rows.restype = c_int
    return lib


def step(kernel, state, base, shift, multiplier):
    assert state.ndim == 1 and state.dtype == np.int32
    assert state.flags.c_contiguous and state.flags.writeable
    result = kernel(len(state), base, shift, multiplier, state.ctypes.data)
    if result < 0:
        raise ArithmeticError(f"Shift square returned {result}")
    return result


def radices(size, base, shift):
    # Different recurrence from the C++ rounding-error calculation.
    powers = [(i*shift+size-1)//size for i in range(size+1)]
    return [base << (j-i) for i, j in zip(powers[:-1], powers[1:], strict=True)]


def value(digits, widths):
    result = mpz(0)
    for digit, width in zip(reversed(digits.tolist()), reversed(widths), strict=True):
        result = result*width+digit
    return result


def reduced(kernel):
    rng = Random(2310)
    checks = primes = labels = updates = 0
    for size in (2, 4, 8, 16, 32, 128, 512):
        for shift in sorted({0, 1, size//2, size//3, rng.randint(0, size//2)}):
            for b in (8, 40, 913408, MAX_BASE):
                widths = radices(size, b, shift)
                n = (mpz(b)**size << shift)+1
                limits = [w//2+3 for w in widths]
                assert prod(widths) == n-1
                for digits in (limits, [(-1)**i*x for i, x in enumerate(limits)],
                               [rng.randint(-x, x) for x in limits]):
                    for multiplier in (1, 3):
                        state = np.array(digits, dtype=np.int32)
                        old = value(state, widths)
                        step(kernel, state, b, shift, multiplier)
                        assert (value(state, widths)-old**2*multiplier) % n == 0
                        assert (np.abs(state) <= limits).all()
                        checks += 1
    for size in (8, 16, 32, 64):
        for b in (40, 56, 176, 208):
            for shift in range(0, size//2+1, 2):
                widths = radices(size, b, shift)
                n = (mpz(b)**size << shift)+1
                assert n % 12 == 5 and (b//(b & -b))**2 < b
                state = np.zeros(size, dtype=np.int32)
                state[0] = 3
                ordinary = mpz(3)
                for bit in bin((n-1)//2)[3:]:
                    multiplier = 3 if bit == "1" else 1
                    step(kernel, state, b, shift, multiplier)
                    ordinary = ordinary**2*multiplier % n
                    assert value(state, widths) % n == ordinary
                    updates += 1
                assert (ordinary == n-1) == bool(fmpz(int(n)).is_prime())
                primes += ordinary == n-1
                labels += 1
    print("Squares, complete reduced tests, primes, checked steps", checks, labels, primes, updates)


def full(kernel, rows, flags):
    # A two-digit repeating input makes an independent exact check possible in linear time.
    base = max(b for b, active in zip(rows, flags, strict=True) if active[-1])
    shift = SIZE//2
    state = np.empty(SIZE, dtype=np.int32)
    state[::2] = base
    state[1::2] = base//2
    started = process_time()
    lifted = step(kernel, state, base, shift, 3)
    seconds = process_time()-started
    assert lifted > 0
    # C = 2b^2. Input V satisfies (C-1)V = -2(b+b^2) modulo C^(D/2)+1.
    c = 2*base**2
    expected = 12*(base+base**2)**2
    coeffs = state[::2].astype(np.int64)+2*base*state[1::2].astype(np.int64)
    shifted = np.roll(coeffs, 1)
    shifted[0] *= -1
    twice = np.roll(shifted, 1)
    twice[0] *= -1
    diff = coeffs-2*shifted+twice
    for j in range(3):
        expected, digit = divmod(expected, c)
        diff[j] -= digit
    assert expected == 0
    # The carry equations telescope to zero modulo C^(D/2)+1.
    carries = (diff+c//2)//c
    assert diff[0]-carries[-1] == c*carries[0]
    assert (diff[1:]+carries[:-1] == c*carries[1:]).all()
    print("Full base, shift, lifted coefficients, CPU seconds", base, shift,
          lifted, round(seconds, 6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="check one prize-size square")
    args = parser.parse_args()
    ctx.prec = 192
    ctx.threads = 1
    parameters = list(bases())
    check_parameters(parameters)
    control_flags = screen(parameters)
    with TemporaryDirectory() as temporary:
        lib = compile_square(temporary)
        survivors, primes = batch_screen(lib, parameters, control_flags)
        check_survival(control_flags, primes)
        independent(parameters, survivors, primes)
        adjustment = extra_depth(parameters, survivors)
        needed, shortest = projections(parameters, survivors, primes, adjustment)
        common_power(parameters, survivors, needed, shortest)
        reduced_batch()
        reduced(lib.shift_square)
        if args.full:
            full(lib.shift_square, parameters, survivors)
