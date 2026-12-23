"""Locate the groups of at most two marked positions using six residues modulo 127."""
from math import prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz

from grid_affine_depth import D_BITS, FACTORS, SHRINK
from grid_affine_projection_sum import sweep
from grid_affine_weighted import (
    BITS, HEIGHT, LEAVES, N, RISK, TWO, WHEEL, harmonic, ratio_upper,
)
from grid_strip_holdout import small_primes


CHARACTERISTIC = 127
FIELD = CHARACTERISTIC**3
CAPACITY = FIELD - 1
ZERO = (0, 0, 0)
ONE = (1, 0, 0)


def field_element(index):
    top, bottom = divmod(index, CHARACTERISTIC)
    high, middle = divmod(top, CHARACTERISTIC)
    assert 0 <= high < CHARACTERISTIC
    return bottom, middle, high


def index_of(value):
    a, b, c = value
    return a + CHARACTERISTIC * (b + CHARACTERISTIC * c)


def add(left, right):
    return tuple((a + b) % CHARACTERISTIC for a, b in zip(left, right, strict=True))


def scale(value, k):
    return tuple(k * a % CHARACTERISTIC for a in value)


def multiply(left, right):
    """Reduce polynomials modulo z^3-3 over F_127."""
    a, b, c = left
    d, e, f = right
    return ((a*d + 3*(b*f + c*e)) % CHARACTERISTIC,
            (a*e + b*d + 3*c*f) % CHARACTERISTIC,
            (a*f + b*e + c*d) % CHARACTERISTIC)


def power(value, exponent):
    result = ONE
    while exponent:
        if exponent & 1:
            result = multiply(result, value)
        value = multiply(value, value)
        exponent >>= 1
    return result


def aggregate(incidences):
    """Accept a stream of (one-based bucket, root multiplicity), with repeats."""
    total, squares = ZERO, ZERO
    for bucket, count in incidences:
        assert 0 < bucket < FIELD
        value = field_element(bucket)
        total = add(total, scale(value, count))
        squares = add(squares, scale(multiply(value, value), count))
    return index_of(total) + FIELD * index_of(squares)


def decode(reading):
    """Distinct nonzero bucket numbers. Three or more marks may alias."""
    if not 0 <= reading < FIELD**2:
        raise ValueError("Reading is outside the two-element encoding")
    second, first = divmod(reading, FIELD)
    total = field_element(first)
    squares = field_element(second)
    delta = add(scale(squares, 2), scale(multiply(total, total), -1))
    difference = power(delta, (FIELD + 1) // 4)
    if multiply(difference, difference) != delta:
        return set()
    return {index_of(scale(add(total, scale(difference, sign)), 64))
            for sign in (-1, 1)} - {0}


def sieve_constants():
    """Exact upward and downward rounding of both finite products."""
    fixed = 1 << 60
    low = high = gap = fixed
    for p in small_primes(1 << 22):
        if p > 19:
            low -= (low + p - 1) // p
            high -= high // p
            gap += (gap + p*(p-1) - 1) // (p*(p-1))
    assert arb("0.21527") < arb(low) / fixed
    assert arb(high) / fixed < arb("0.21528")
    assert arb(gap) / fixed < arb("1.01064")
    assert 22 * 2**22 - D_BITS < -1002
    return arb(low) / fixed, arb(high) / fixed, arb(gap) / fixed


def probabilities():
    density = prod(arb(p) / (p - 1) for p in FACTORS)
    assert WHEEL == 128 * prod(FACTORS)
    mean = density / (N * TWO.log())
    assert mean > TWO**-30 and LEAVES / (TWO**(BITS - 1) - 1) < TWO**-492
    step_bits = N - BITS * LEAVES - WHEEL.bit_length()
    zbits = D_BITS // 2 - 1024
    assert 2 * zbits - D_BITS <= -2048
    mult = (1 + TWO**-492) * harmonic(22, zbits).exp() * N / zbits
    error = TWO**-86 * WHEEL * HEIGHT * TWO.log()
    ratio = ratio_upper(22, 1, error)
    assert ratio < arb("1.13930")
    low, high, gap = sieve_constants()
    assert gap * mult < arb("3.5")
    print("Prime rate, total/prime upper, pair coefficient", mean.str(12),
          ratio.str(11), (gap * mult).str(11))
    for rows, bits, group, minimum in (
            (1120, 15, 4, "0.51241"), (320, 17, 5, "0.52388"), (384, 17, 6, "0.53280")):
        width = 1 << bits
        assert width < 2**22 and step_bits - bits - SHRINK.bit_length() > D_BITS
        mu_low, mu_high = width * mean * (1 - TWO**-26), width * mean * (1 + TWO**-58)
        marked = ratio * mu_high
        # Per ordered pair the rounding remainder is at most 2^-2047.
        pairs = gap * mult * width * mean * marked + width**2 * TWO**-2047
        assert 0 < pairs < mu_low < marked < 1
        prime_only = mu_low - pairs
        hit = rows * prime_only * (1 - marked)**(rows-2) * (
            1 - marked + arb(rows-1) / 2 * (2 * marked - mu_low - pairs))
        # Bernstein for row survivor fractions, conditional on a good q.
        variance = high / width + gap * high**2 - low**2 + TWO**-990
        excess = arb(CAPACITY * group) / (width * rows) - high - TWO**-1000
        assert 0 < variance < arb("0.00051") and excess > 0
        overflow = (-rows * excess**2 / (2 * (variance + excess/3))).exp()
        lower = hit - overflow - RISK - (2*group)*LEAVES*TWO**(1-BITS)
        assert lower > arb(minimum)
        print("Rows, length, positions, max proofs, raw lower, overflow upper, net lower",
              rows, width, rows * width, 2 * group, hit.str(11),
              overflow.str(9), lower.str(11))


def check_codec():
    assert fmpz(CHARACTERISTIC).is_prime() and pow(3, 42, 127) != 1
    assert FIELD % 4 == 3 and (FIELD**2 - 1).bit_length() == 42
    assert decode(0) == set()
    # Three marks in two groups already exceed the guarantee.
    assert decode(aggregate([(1, 128), (1, 128), (2, 128)])) == set()
    rng = Random(2310)
    values = [1, 126, 127, 128, 127**2, FIELD-2, FIELD-1]
    values += [rng.randrange(1, FIELD) for _ in range(100)]
    for a in values:
        assert index_of(field_element(a)) == a
        assert decode(aggregate([(a, 128**5)])) == {a}
        for b in values:
            result = aggregate([(a, 128**2), (b, 128**3)])
            assert decode(result) == {a, b}
    print("Single, repeated and distinct pairs tested", len(values) * (len(values) + 1))


def check_grid():
    """Use actual counts of roots on small inputs, then test all decoded candidates."""
    q = 12_289
    x = 1 << 39
    step = 768*q
    length = (x + step - 1) // step
    first = 1 + 256*q*pow(256*q, -1, 3) + step*length
    assert first + step*length < 257**5
    started = process_time()
    raw, marks = sweep(first, step, length)
    elapsed = process_time() - started
    # Here the raw counts are at most 128^4, so none wrap modulo 2^32+1.
    assert length == 58250 and sum(marks) == 6404
    assert [c % 127 for c in raw] == marks
    prime = [bool(fmpz(first + step*i).is_prime()) for i in range(length)]
    assert sum(prime) == 6330
    assert all(not p or c == 128 for p, c in zip(prime, raw, strict=True))
    # Small nonconsecutive blocks from the same underlying progression.
    order = list(range(length))
    Random(2310).shuffle(order)
    group = 4
    block = 12
    successes = guarantees = extra = tests = 0
    for base in range(0, length, block):
        chosen = order[base:base+block]
        buckets = decode(aggregate((i // group + 1, raw[j]) for i, j in enumerate(chosen)))
        selected = [j for i, j in enumerate(chosen) if i // group + 1 in buckets]
        assert len(selected) <= 2 * group
        hits = [j for j in chosen if marks[j]]
        if len(hits) <= 2:
            assert set(hits).issubset(selected)
            guarantees += any(prime[j] for j in hits)
        else:
            extra += 1
        successes += any(prime[j] for j in selected)
        tests += 1
    print("Blocks, guaranteed hits, successes, overloaded blocks, root-count CPU seconds",
          tests, guarantees, successes, extra, round(elapsed, 4))
    assert (tests, guarantees, successes, extra) == (4855, 2948, 2948, 691)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    probabilities()
    check_codec()
    check_grid()
