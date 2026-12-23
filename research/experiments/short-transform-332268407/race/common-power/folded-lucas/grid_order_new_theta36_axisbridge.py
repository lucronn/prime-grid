"""Test whether an exact endpoint and a folded stride retain binary prefix parity."""
from collections import defaultdict
from math import isqrt
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time_ns

from flint import arb, ctx, fmpz

from grid_affine_depth import MAX_SMALL_CONDUCTOR, N, TWO, W
from grid_order_new_theta36_axisprefix import MAX_WIDTH, compile_reader, constraints
from grid_order_new_theta36_line import K_BITS, coefficients
from grid_order_new_theta36_screenyield import prove
from principal_phase_table import lucas_lehmer


LOW_BITS = 3473


def bounds():
    low, high, second, false, loss, _ = constraints()
    width = MAX_WIDTH
    assert width == 19_350_000
    assert 4*W*width*(1 << LOW_BITS) < 2**3524
    assert 110_948_864+3524 < N-1
    short = width*TWO**(32-100)
    assert short < TWO**-43
    relative = 2*TWO**(27+100-143)+2*TWO**(44+100-160)
    assert relative == TWO**-14
    exceptional = MAX_SMALL_CONDUCTOR//(4*W)+1
    assert exceptional == 668
    brun = 2*N*(1+TWO**-492)/(K_BITS-LOW_BITS-100)
    assert brun < arb("3.004")
    ordinary = (1+relative)*(1+TWO**-492)
    gap = arb("1.01064")*ordinary + arb("2.004")*arb("1.234")/exceptional
    other_primes = width*high*gap
    assert other_primes < arb("0.499")
    prime_error = width*low-width**2*second-high-short-loss
    mark_error = prime_error-width*false
    assert mark_error > arb("0.24136469")
    print("Nonanchor prime mean upper, prime parity error lower, mark error lower",
          *(value.str(14) for value in (other_primes, prime_error, mark_error)))


def reduced():
    """Exhaust all starts and strides. Give the fold even the exact triangular cutoff."""
    q, x, width = 5, 1 << 15, 4
    step = 24*q
    k = (x+step-1)//step
    maximum = (q-1)//2 + q*(2*k-1+(width-1)*(3*k-1))
    _, marks = coefficients(maximum+1)
    lines = []
    for a in range(k, 2*k):
        start = (q-1)//2+q*a
        for b in range(2*k, 3*k):
            d = q*b
            top = start+(width-1)*d
            bit = sum(marks[start:top+1:d]) % 2
            lines.append((top, d, bit))
    print("Reduced lines, errors answering zero", len(lines), sum(bit for _, _, bit in lines))
    for period in (4, 8, 16, 32):
        folded = bytearray(len(marks))
        for j, bit in enumerate(marks):
            folded[j] = bit ^ (folded[j-period] if j >= period else 0)
        groups = defaultdict(lambda: [0, 0])
        misses = 0
        for top, d, bit in lines:
            answer = 0
            for i in range(width):
                answer ^= folded[top-(i*d) % period]
            misses += bit != answer
            groups[top, d % period][bit] += 1
        optimal = sum(min(counts) for counts in groups.values())
        assert 0 < optimal <= misses
        print("Period, cyclic errors, optimal errors given endpoint and stride residue",
              period, misses, optimal)


def small_pair(reader):
    """Compare identical endpoints, all low 20 bits and different true parities."""
    lines = ((7_619_654, 8_947_850), (4_473_926, 9_996_426))
    k = ((1 << 29)+119)//120
    assert lines[0][1] % 2**20 == lines[1][1] % 2**20
    for (a, b), expected in zip(lines, (1, 0), strict=True):
        assert k <= a < 2*k <= b < 3*k
        labels = [61+120*(a+i*b) for i in range(4)]
        top, d = (labels[-1]-13)//24, 5*b
        assert top == 172_316_022
        counts = []
        for n in labels:
            remainders = (n-12*y*y for y in range(1, isqrt(n//12)+1, 2))
            counts.append(sum(isqrt(value)**2 == value for value in remainders))
        assert [c % 2 for c in counts] == [int(fmpz(n).is_prime()) for n in labels]
        assert sum(counts) % 2 == expected
        prefix, direct = [], []
        for _ in range(11):
            before = process_time_ns()
            answer = reader.binary_prefix(top, d)
            prefix.append(process_time_ns()-before)
            assert answer == expected
            before = process_time_ns()
            parity = sum(int(fmpz(n).is_prime()) for n in labels) % 2
            direct.append(process_time_ns()-before)
            assert parity == expected
        print("Coordinate counts, prefix and direct prime parity CPU us",
              counts, median(prefix)/1e3, median(direct)/1e3)


def certified_pair():
    """Verify opposite bits at the same endpoint with every low 3473 stride bit shared."""
    assert fmpz(2203).is_prime() and lucas_lehmer(2203)
    q, x, period = (1 << 2203)-1, 1 << 5705, 1 << LOW_BITS
    step = 4*W*q
    k = (x+step-1)//step
    offset = 4_926_463_288_041_923_827_422
    starts = (k+3*period+offset, k+offset)
    strides = (2*k, 2*k+period)
    rows = []
    for a, b in zip(starts, strides, strict=True):
        assert k <= a < 2*k <= b < 3*k
        labels = [1+step//2+step*(a+i*b) for i in range(4)]
        assert all(x < n < q**3 and n % 24 == 13 for n in labels)
        rows.append(labels)
    assert rows[0][-1] == rows[1][-1]
    assert (step//24)*(strides[1]-strides[0]) % period == 0
    assert prove(rows[0][0], [q], 0, 2)
    # Each remaining distinct label has an inert prime to exponent exactly one.
    for n, p in zip(rows[0][1:]+rows[1][:3], (23, 29, 41, 47, 53, 59), strict=True):
        assert fmpz(p).is_prime() and p % 3 == 2 and n % (p*p) == p
    print("Certified prime bits, common low stride bits, prefix answers",
          rows[0][0].bit_length(), LOW_BITS, (1, 0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 192
    bounds()
    reduced()
    with TemporaryDirectory() as folder:
        small_pair(compile_reader(folder))
    certified_pair()
