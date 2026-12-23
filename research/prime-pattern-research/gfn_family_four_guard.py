"""Check a necessary centered-square range on the public fourth-power census."""

from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
from math import prod
from mmap import ACCESS_READ, mmap
from pathlib import Path
from sys import byteorder

from flint import arb, ctx, fmpz


N = 1 << 21
M = N // 2
NATIVE = 1_103_626_241
CAPS = (NATIVE, 1_174_929_409, (1 << 31) - 1, (1 << 32) - 1)
CENSUS = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"
QUOTA = 1_548_532
# Raw half-width / C^2. The perturbation is strictly smaller than 2^-100.
EDGE = Fraction(8785, 2) - Fraction(1, 1 << 100)


def fair_tail(trials, d):
    """Two-sided tail of the sum of independent fair signs, including equality."""
    start = (trials + d + 1) // 2
    log_mass = (arb(trials + 1).lgamma() - arb(start + 1).lgamma()
                - arb(trials - start + 1).lgamma() - trials * arb(2).log())
    term = 2 * log_mass.exp()
    partial = arb(0)
    for j in range(start, start + 2048):
        partial += term
        term *= trials - j
        term /= j + 1
    end = start + 2048
    ratio = arb(trials - end) / (end + 1)
    assert 0 < ratio < 1
    return partial, partial + term / (1 - ratio)


def pair_bound(d):
    t = arb(d) / M
    return 4 * (-2*d*t + M*t**2 + M*t**4/2).exp()


def tails():
    budget = arb("2e-11")
    for d in (6866, 6868):
        low, high = fair_tail(M, d)
        assert (low > budget if d == 6866 else high < budget)
        print("Single coefficient", d, low.str(14), high.str(14))
    for d in (8785, 8786):
        odd_min, odd_max = fair_tail(M, d)
        even_min, even_max = fair_tail(M - 1, d)
        # Sum four sign pairs over n(n-1)/2 unordered pairs of positions.
        debit = (N * (N - 1) // 2) * pair_bound(d)
        low = M * (odd_min + even_min) - debit
        high = M * (odd_max + even_max)
        assert 0 < debit < arb("9.57e-20")
        assert (low > budget if d == 8785 else high < budget)
        print("Whole square", d, low.str(15), high.str(15), "pair debit", debit.str(12))


def coverage(live, width, radius):
    """Count z with 16*radius*z^8 < width, no floating-point eighth root."""
    top = width * radius.denominator
    scale = 16 * radius.numerator
    lo, hi = 0, len(live)
    while lo < hi:
        mid = (lo + hi) // 2
        if scale * live[mid]**8 < top:
            lo = mid + 1
        else:
            hi = mid
    assert lo == 0 or scale * live[lo - 1]**8 < top
    assert lo == len(live) or top <= scale * live[lo]**8
    return lo


def positions(live, twice_width, rank, even_only):
    """Bound the number of preselected positions with the smaller width."""
    c = 4 * live[rank - 1]**4
    d = twice_width // c**2 + 1
    assert d * c**2 > twice_width + 2 * N * (c + 1)
    trials = (M-1,) if even_only else (M-1, M)
    single = min(fair_tail(n, d)[0] for n in trials)
    pair = pair_bound(d)
    budget = arb("2e-11")
    limit = int((budget / single).floor().unique_fmpz())
    assert limit < M and limit * single < budget
    assert (limit + 1) * (single - limit * pair / 2) > budget
    print("Rank, even only, threshold, maximum cheap positions", rank, even_only, d, limit)
    return limit


def variable_precision(live, ten, eleven):
    lower = 8500
    upper = 8800
    budget = arb("2e-11")
    while upper - lower > 1:
        d = (upper + lower) // 2
        lo, hi = fair_tail(M - 1, d)
        if M * hi < budget:
            upper = d
        else:
            debit = (M * (M - 1) // 2) * pair_bound(d)
            assert M * lo - debit > budget
            lower = d
    assert lower % 2 == 1
    radius = Fraction(lower, 2) - Fraction(1, 1 << 100)
    print("Even-only threshold, eleven fields with odd parity", lower,
          coverage(live, eleven, 2*radius))
    assert positions(live, ten << 29, 1, False) == 0
    for rank in (1_521_343, QUOTA):
        cheap = positions(live, ten << 30, rank, False)
        print("Mean extra bits at least", float(30 - Fraction(cheap, N)))
        positions(live, eleven, rank, True)


def inventory(live):
    primes = [q for q in range(1 + N//4, 1 << 32, N//4) if fmpz(q).is_prime()]
    assert len(primes) == 804
    print("Field primes", len(primes))
    radii = (3432, 4392, EDGE, EDGE - 1, 5450)
    print("Cap, bits, counts at 3432, 4392, sharp, sharp-1, 5450")
    for cap in (*CAPS, None):
        if cap is None:
            product = 1 << 320
        else:
            stop = bisect_right(primes, cap)
            product = prod(primes[stop-10:stop])
        bits = 0
        while coverage(live, product << bits, EDGE) < QUOTA:
            bits += 1
        for b in range(bits - 2, bits + 1):
            counts = [coverage(live, product << b, r) for r in radii]
            assert (counts[2] >= QUOTA) == (b == bits)
            print(cap or "ideal", b, *counts)
            if cap == NATIVE and b == 29:
                assert counts[:2] == [3_160_834, 806_230]
                assert coverage(live, product << b, 4391) == 807_940
                assert counts[2:4] == [805_381, 807_084]
                subset = counts[2]

    for radius in (EDGE, 5450):
        previous = 0
        for i in range(10, len(primes) + 1):
            width = prod(primes[i-10:i]) << 29
            count = coverage(live, width, radius)
            if count >= QUOTA:
                print("First cap at 29 bits", float(radius), primes[i-2], previous,
                      primes[i-1], count)
                break
            previous = count
        else:
            raise AssertionError("no suitable field cap")

    end = bisect_right(primes, NATIVE)
    eleven = prod(primes[end-11:end])
    print("11 fields, no parity, sharp and design",
          coverage(live, eleven, 2 * EDGE), coverage(live, eleven, 2 * 5450))
    assert coverage(live, eleven, 5450) == len(live)
    print("11 fields plus parity, design", len(live))
    variable_precision(live, prod(primes[end-10:end]), eleven)
    return subset


def sensitivity(live, subset):
    """Optimistic outputs under an assumed rate. No prime probability theorem."""
    height = (N * arb(4 * live[0]**4).log() / arb(2).log()).floor().unique_fmpz() + 1
    assert height == 332_193_014
    rate = arb.const_euler().exp() * 85 / height
    goal = arb("0.500089126765061")
    jobs = ((1 - goal).log() / (1 - rate).log()).ceil().unique_fmpz()
    assert jobs == 1_521_343
    assert 1 - (1-rate)**(jobs-1) < goal <= 1 - (1-rate)**jobs
    print("Assumed 85-bit rate, minimum independent jobs", rate.str(15), jobs)
    for size in (subset, 806_230, 807_940):
        gross = 1 - (1-rate)**size
        union = size * rate
        required = (1 - (1-goal)**(arb(1)/size)) / rate
        assert gross < union < goal
        print("Pool, independent, union, required multiplier",
              size, gross.str(13), union.str(13), required.str(13))
    fraction = Fraction(subset, QUOTA)
    print("Full-price jobs, max share, 1/11 saving, cut for 1%",
          QUOTA-subset, float(fraction), float(fraction/11), float(1/(100*fraction)))


def check_redraw(live):
    assert len(live) == 4_093_353
    assert (live[0], live[-1]) == (589_415_146_570, 640_079_089_663)
    for z in (live[0], live[QUOTA - 1], live[-1]):
        c = 4 * z**4
        assert c % 4 == 0 and c > 1 << 158
        assert (N * (c + 1) << 100) < c**2
        count = 0
        for u in range(4, 65536, 8):
            h = ((c//2 << 16) + u*c) // (c << 16)
            assert h == u >> 15
            count += h
            for incoming in (-1, 0, 1):
                x = c//2 - c*h + incoming
                assert abs(x) <= c and x % 2 == incoming % 2
        assert count == 4096
    print("Redraw checks at three radices", 3 * 8192 * 3)


def main():
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="sorted public 40-bit live.bin")
    path = parser.parse_args().live
    with ctx.workprec(192), path.open("rb") as source, mmap(source.fileno(), 0, access=ACCESS_READ) as data:
        assert byteorder == "little" and sha256(data).hexdigest() == CENSUS
        with memoryview(data).cast("Q") as live:
            check_redraw(live)
            tails()
            subset = inventory(live)
            sensitivity(live, subset)


if __name__ == "__main__":
    main()
