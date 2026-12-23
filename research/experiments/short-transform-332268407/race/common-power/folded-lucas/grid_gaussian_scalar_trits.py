"""Check a periodic ternary carry detector on the scalar prime grid."""

from collections import Counter
from math import isqrt
from random import Random
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fq_default_ctx

from grid_gaussian_scalar import Layout

BASE = fmpz(3)
FIELD_SIZE = 3**15
FIELD = fq_default_ctx(3, 15, 'x')
POSITIONS = 1 << 23


def perturbation(n, period):
    """Return the numerator and denominator of the one-trit displacement."""
    power = fmpz(1)
    j = 0
    while 3 * power < n:
        power *= 3
        j += 1
    a, ell = (1, j) if n < 2 * power else (2, j + 1)
    assert 1 <= ell < period
    p = a * BASE**(period - ell)
    q = BASE**period - 1
    assert q < n*p < 2*q
    return p, q


def digit(num, den, position):
    modulus = 3 * den
    return int((pow(BASE, position, modulus) * num % modulus) // den)


def contrast(n, displaced, position):
    num, den = displaced
    return (digit(num, den, position) - digit(1, n, position)) % 3


def encode(rank):
    digits = []
    while rank:
        rank, trit = divmod(rank, 3)
        digits.append(trit)
    return FIELD(digits or [0])


def unpack(x):
    return sum(int(c)*3**i for i, c in enumerate(x.to_list()))


def words(ranks):
    first = FIELD.zero()
    second = FIELD.zero()
    for rank in ranks:
        x = encode(rank)
        first += x
        second += x*x
    return first, second


def recover(first, second):
    # Only use under a bound of two hits, with zero reserved for padding.
    diff_squared = 2*second - first*first
    diff = diff_squared ** ((FIELD_SIZE + 1)//4)
    assert diff*diff == diff_squared
    pair = (2*(first + diff), 2*(first - diff))
    return sorted(unpack(x) for x in pair if x != FIELD.zero())


def field_checks():
    assert FIELD.modulus().is_irreducible()
    rng = Random(332268407)
    samples = [[], [1], [POSITIONS], [1, POSITIONS], [1, 2]]
    samples += [rng.sample(range(1, POSITIONS+1), size) for size in (1, 2)
                for _ in range(512)]
    for ranks in samples:
        assert recover(*words(ranks)) == sorted(ranks)
    assert words([3, 4, 5]) == words([1, 2])
    print("Locator checks, explicit collision", len(samples), [3, 4, 5], [1, 2])


def controls():
    """Direct integer division on small cases independent of digit jumps."""
    count = hits = 0
    period = 16
    for n in range(33, 10_000, 32):
        if n % 12 != 5:
            continue
        position = (n-1)//2
        p, q = map(int, perturbation(n, period))
        full = 3**position
        pair = (full // n % 3, (full * (q+n*p)) // (n*q) % 3)
        prime = all(n % k for k in range(2, 1 + isqrt(n)))
        assert pair[1] - pair[0] == prime
        assert contrast(fmpz(n), (fmpz(q+n*p), fmpz(n*q)), position) == prime
        count += 1
        hits += prime
    print("Small integer controls, hits", count, hits)


def benchmark():
    """Compare individual tests to two separately evaluated reciprocal digits."""
    w = fmpz.primorial_ui(19) // 6
    batches = []
    periods = Counter()
    flag_counts = Counter()
    for shape in (Layout(2, 4, 6, 24), Layout(3, 4, 6, 24), Layout(2, 4, 24, 64)):
        h = shape.common * shape.multiplier(shape.rows-1)
        first = max(shape.width, (w*h).bit_length()) + 1
        first += (first % 2 == 0)
        weights = [shape.weight(t) * shape.multiplier(t) * b
                   for t in range(shape.rows) for b in shape.seeds]
        for s in range(first, first+32, 2):
            scale = w << s
            position = scale*h//2
            labels = [1 + scale*v for v in weights]
            bits = max(labels).bit_length()
            period = 1 << bits.bit_length()
            assert position % period == 0 and bits < 2*s
            periods[period] += len(labels)
            rows = []
            for n in labels:
                p, q = perturbation(n, period)
                rows.append((n, (q+n*p, n*q), position, (n-1)//2))
            flags = [int(n.is_prime()) for n in labels]
            ranks = [i for i, flag in enumerate(flags, 1) if flag]
            flag_counts[len(ranks)] += 1
            digits = [contrast(n, fraction, position) for n, fraction, _, _ in rows]
            assert digits == flags
            if len(ranks) <= 2:
                before = words(i for i, n in enumerate(labels, 1)
                               for _ in range(digit(1, n, position)))
                after = words(i for i, (_, frac, _, _) in enumerate(rows, 1)
                              for _ in range(digit(*frac, position)))
                assert recover(after[0]-before[0], after[1]-before[1]) == ranks
            batches.append((rows, flags))
    samples = [[], [], []]
    methods = [
        lambda n, fraction, m, e: pow(BASE, e, n) == n-1,
        lambda n, fraction, m, e: pow(BASE, m, n) == n-1,
        lambda n, fraction, m, e: contrast(n, fraction, m),
    ]
    for round_id in range(3):
        for j in range(3):
            slot = (round_id+j) % 3
            method = methods[slot]
            start = process_time()
            for rows, expected in batches:
                assert [method(*row) for row in rows] == expected
            samples[slot].append(process_time()-start)
    times = list(map(median, samples))
    print("Labels by period, batches by hit count", dict(periods), dict(flag_counts))
    print("CPU s median direct, common exponent per label, two trits", times)
    print("Cost ratios to direct", [round(when/times[0], 3) for when in times])


def pulses():
    """Use an eight- or sixteen-step period so all phases can be tested."""
    samples = primes = hits = 0
    for s in (15, 16, 17, 18):
        w = 1 if s % 2 == 0 else 5
        coeffs = [1, 7, 13, 19, 25, 31]
        odd = w
        for v in coeffs:
            odd *= v
        largest = 1 + (w*max(coeffs) << s)
        a0 = max(s-4, (largest.bit_length()+1)//2)
        pulse_period = 1 << (s-a0)
        step = odd << a0
        period = 32
        for v in coeffs:
            n = fmpz(1 + (w*v << s))
            assert n % 12 == 5 and n < 1 << (2*a0) and step % period == 0
            prime = int(n.is_prime())
            primes += prime
            p, q = perturbation(n, period)
            for j in range(1, 33):
                flag = contrast(n, (q+n*p, n*q), step*j)
                assert flag == prime * (j % pulse_period == pulse_period//2)
                hits += flag
                samples += 1
    print("Pulse samples, prime inputs, pulses", samples, primes, hits)


def target():
    """Certify ternary places, without computing any prize-size digit."""
    shape = Layout(15, 256, 24, 328)
    s = 235_387_244
    period = 1 << 28
    w = fmpz.primorial_ui(1 << 26) // 6
    assert w.bit_length() == 96_805_568 and w % 3 == 1
    log3 = arb(3).log()
    log2 = arb(2).log()/log3
    log_scale = s*log2 + arb(w).log()/log3
    correction = arb(shape.correction).log()/log3
    # Floor the four logarithms to 75 fractional bits. Compress each row
    # to 34 such bits only after multiplying the slope by its index.
    unit = 1 << 34
    extra = 41

    def scaled(value):
        return int((value * (unit << extra)).floor().unique_fmpz())

    origin = scaled(log_scale)
    slope = scaled(shape.digit_bits*log2)
    adjust = scaled(correction)
    col = np.array([scaled(arb(b).log()/log3) >> extra for b in shape.seeds],
                   dtype=np.int64)
    row = np.array([(origin + t*slope + (t.bit_count() % 2)*adjust) >> extra
                    for t in range(shape.rows)], dtype=np.int64)
    assert int(row.max()) + int(col.max()) + 4 < 1 << 63
    threshold = scaled(log2) >> extra
    by_a = [0, 0]
    min_place, max_place = period, 0
    for first in range(0, shape.rows, 128):
        lower = row[first:first+128, None] + col
        j, rem = np.divmod(lower, unit)
        # The actual log is strictly between lower and lower + 3 units.
        assert (rem + 3 < unit).all()
        one = rem + 3 < threshold
        two = rem > threshold + 1
        assert (one | two).all()
        places = j + two
        min_place = min(min_place, int(places.min()))
        max_place = max(max_place, int(places.max()))
        by_a[0] += int(one.sum())
        by_a[1] += int(two.sum())
    assert sum(by_a) == POSITIONS and 1 <= min_place <= max_place < period
    assert s-1 >= period.bit_length()-1
    largest = log_scale + correction + (shape.rows-1)*shape.digit_bits*log2
    largest += arb(shape.seeds[-1]).log()/log3 + arb(2)**-300
    a0 = 171_470_346
    assert largest < (2*a0)*log2
    print("Perturbation positions, counts a=1 and 2", min_place, max_place, by_a)
    print("log2 first pulse index, log2 period", s-1-a0, s-a0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 160
    ctx.threads = 1
    begin = process_time()
    controls()
    field_checks()
    benchmark()
    pulses()
    target()
    print("Total CPU s", round(process_time()-begin, 4))
