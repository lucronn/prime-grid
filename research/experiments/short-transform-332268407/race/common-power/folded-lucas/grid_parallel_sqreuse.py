"""Prime-prefix extensions, finite screened density, and a sparse Proth example."""
from hashlib import sha256
from math import comb, factorial, gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes

DIGITS = 100_000_001
P = 136_279_841
BITS = 332_192_811
EXPONENT = (BITS + 1)//2
TAIL = BITS - P - EXPONENT
RECORD = 41_024_320
TRIALS = 14


def mertens_bounds(log_x):
    """Dusart, Theorem 6.12. Bound prod(p/(p-1)) at p <= x."""
    assert log_x > arb(2973).log()
    main = arb.const_euler().exp()*log_x
    delta = arb("0.2")/log_x**2
    return main*(1 - delta), main*(1 + delta)


def check_sieve_error(min_log_z, max_log_z):
    small_lo, _ = mertens_bounds(min_log_z/10)
    _, small_hi = mertens_bounds(max_log_z/10)
    _, min_cutoff_hi = mertens_bounds(min_log_z)
    _, max_cutoff_hi = mertens_bounds(max_log_z)
    # The ratio of the two Dusart envelopes decreases with the cutoff.
    ratio = min_cutoff_hi/small_lo
    assert small_hi < 1_200_000 and small_hi.log() < 14
    assert ratio < 11 and ratio.log() < arb("2.31")
    assert max_cutoff_hi < 12_000_000
    first = 1_200_000*arb(14)**80/factorial(80)
    second = 11*arb("2.31")**26/factorial(26)
    assert first + second + 2*first*second < arb("1e-15")
    print("Relative truncation error ceiling", float(first + second + 2*first*second))


def success(probability):
    return 1 - (1 - probability)**TRIALS


def audit_interval(name, log_h, max_cutoff, upper, lower=None):
    ln10 = arb(10).log()
    assert 34*max_cutoff*ln10 + 40*ln10 < log_h
    epsilon = arb("1e-12")
    for cutoff in (128*arb(2).log(), max_cutoff*ln10):
        low, high = mertens_bounds(cutoff)
        cap = upper*high/(1 - epsilon)
        required = int((-arb(2).log()/(1 - cap).log()).ceil().unique_fmpz())
        print(name, "log10(z)", float(cutoff/ln10), "rate ceiling", float(cap),
              "14-test ceiling", float(success(cap)), "necessary trials", required)
        if lower is not None:
            floor = lower*low/(1 + epsilon)
            print("14-test floor", float(success(floor)))
        if cutoff > 100:
            if lower is None:
                assert success(cap) < arb("0.5")
            else:
                _, before = mertens_bounds((max_cutoff - 1)*ln10)
                previous = upper*before/(1 - epsilon)
                assert success(previous) < arb("0.5") < success(floor)
                print("Previous cutoff 14-test ceiling", float(success(previous)))


def target_bounds():
    ln10, ln2 = arb(10).log(), arb(2).log()
    assert (P - 1)*ln2 > (RECORD - 1)*ln10 and P*ln2 < RECORD*ln10
    assert (BITS - 1)*ln2 > (DIGITS - 1)*ln10 and BITS*ln2 < DIGITS*ln10
    assert EXPONENT % 2 == TAIL % 2 == 0 and BITS == 2*EXPONENT - 1
    assert TAIL == 29_816_564
    check_sieve_error(128*ln2, 2_712_122*ln10)
    # Fiori, Kadiri and Swidinsky, Corollary 22, applied at both endpoints.
    root = ((DIGITS - 1)*ln10).sqrt()
    pnt_error = 2*arb("9.2211")*10**5500*root*(-arb("0.8476")*root).exp()
    assert pnt_error < arb("1e-80")
    audit_interval("short", (DIGITS - 5500)*ln10, 2_712_122,
                   1/((DIGITS - 1)*ln10) + pnt_error,
                   1/(DIGITS*ln10) - pnt_error)
    log_h = (DIGITS - RECORD)*ln10
    audit_interval("record decimal", log_h, 799_746, 2/log_h)
    log_h = TAIL*ln2 - arb(6).log()
    audit_interval("record binary Proth", log_h, 121_715, 2/log_h)
    reference_tests = 365*86_400/(arb("0.006689922")*(BITS - 1))
    assert TRIALS < reference_tests < TRIALS + 1
    print("Reference annual chains", float(reference_tests))


def bonferroni_controls():
    """Exhaust the actual two-block inequalities and the independent expectation."""
    groups = ((5, 7, 11, 13), (17, 19, 23, 29))
    period = prod(groups[0])*prod(groups[1])
    sums = [0, 0, 0]
    # One CRT cell per divisibility pattern, with its exact multiplicity.
    for mask in range(1 << 8):
        # A nonzero residue has p-1 choices.
        weight = prod(1 if mask >> i & 1 else p - 1
                      for i, p in enumerate(groups[0] + groups[1]))
        left, right = (mask & 15).bit_count(), (mask >> 4).bit_count()
        a, b = comb(left, 2), comb(right, 2)
        u, v = 1 - left + a, 1 - right + b
        lower, upper = u*v - a*v - b*u, u*v
        actual = int(mask == 0)
        assert lower <= actual <= upper
        for i, value in enumerate((lower, actual, upper)):
            sums[i] += weight*value
    assert sums[1] == prod(p - 1 for group in groups for p in group)
    assert 0 < sums[0] < sums[1] < sums[2]
    print("CRT period, lower, actual, upper", period, *sums)


def sparse_residue(p, exponent, tail, j, modulus):
    leading = (pow(2, p, modulus) - 1)*pow(2, exponent + tail, modulus)
    return (1 + leading + (6*j + 3)*pow(2, exponent, modulus)) % modulus


def sieve(p, exponent, tail, length, bound):
    keep = bytearray([1])*length
    for prime in small_primes(bound):
        if prime <= 3:
            continue
        origin = sparse_residue(p, exponent, tail, 0, prime)
        step = 6*pow(2, exponent, prime)
        start = -origin*pow(step, -1, prime) % prime
        keep[start::prime] = bytes(len(range(start, length, prime)))
    return keep


def signed_proth(n, p, exponent, tail, suffix):
    """Accumulate the suffix product during the shared repeated squarings."""
    value = 3
    for _ in range(exponent - 1):
        value = value*value % n
    product = 1
    for i in range(tail):
        if suffix >> i & 1:
            product = product*value % n
        value = value*value % n
    negative = value
    for _ in range(p):
        value = value*value % n
    return (value*product + negative) % n == 0


def proth_controls():
    tested = primes = 0
    for p in (3, 5, 7, 13):
        prefix = 2**p - 1
        assert fmpz(prefix).is_prime()
        for tail in range(4, 13, 2):
            exponent = p + tail + 1
            count = ((1 << tail) + 2)//6
            keep = sieve(p, exponent, tail, count, 251)
            primorial = prod(small_primes(251))
            for j in range(count):
                k = (prefix << tail) + 6*j + 3
                n = (k << exponent) + 1
                assert n >> (tail + exponent) == prefix
                assert k % 6 == 1 and k < 2**exponent and n % 24 == 17
                assert keep[j] == (gcd(n, primorial) == 1)
                test = pow(3, (n - 1)//2, n) == n - 1
                assert signed_proth(n, p, exponent, tail, 6*j + 3) == test
                assert test == bool(fmpz(n).is_prime())
                tested += 1
                primes += test
    assert (tested, primes) == (3644, 465)
    print("Reduced Proth extensions, primes", tested, primes)


def sample_target():
    size = 1 << 20
    limit = 65_535
    keep = sieve(P, EXPONENT, TAIL, size, limit)
    wheel = prod(small_primes(limit))
    # Independent sparse expansion. Avoid allocating the 332-million-bit numbers.
    first = (1 + pow(2, BITS, wheel) - pow(2, BITS - P, wheel)) % wheel
    shift = pow(2, EXPONENT, wheel)
    for i in range(256):
        j = (i*274_273 + 17) % size
        assert keep[j] == (gcd(first + (6*j + 3)*shift, wheel) == 1)
    digest = sha256(keep).hexdigest()
    assert keep.count(1) == 159_432
    assert digest == "ebe600b2856fab10e618c35fce99995c69e939f0597d26520ccd23f37832fe4e"
    print("Short target sample, survivors, digest", size, keep.count(1), digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for validation.")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    target_bounds()
    bonferroni_controls()
    proth_controls()
    sample_target()
    print("CPU seconds", process_time() - start)
