"""Direct strip costs and finite-pool limits for independent rough surrogates."""
from collections import defaultdict
from math import comb, factorial, isqrt
from time import process_time

from flint import arb, ctx, fmpz

from grid_sphere_order import MIRRORS
from grid_strip_holdout import small_primes
from grid_translate_family import B, COUNTS, E, J, LIMIT, R, lifts, progressions, screen
from proth_interval_budget import SLOTS, TEST, YEAR, mertens


POOL = 15_797_851
START = 24
MAX_BITS = 11_200_000
LOW_BITS = 2*R+26
EXTRA = {int(row.split()[0]) for row in MIRRORS.read_text().splitlines()}


def mirror_check():
    """Check that the other root of each known divisor is already excluded."""
    factors = defaultdict(set)
    for line in MIRRORS.read_text().splitlines():
        p, j, _ = map(int, line.split())
        factors[p].add(j)
    other = 0
    for p, labels in factors.items():
        assert (1 << 34) < p < (1 << 41) and fmpz(p).is_prime()
        for j in labels:
            assert (pow(2, E, p) - (1+j*pow(2, R, p))**2) % p == 0
            k = (-pow(2, 1-R, p)-j+p//2) % p-p//2
            if abs(k) <= J and k % 12 in COUNTS and k not in labels:
                assert any((pow(2, E, q)-(1+k*pow(2, R, q))**2) % q == 0
                           for q in small_primes(LIMIT))
                other += 1
    assert len(factors) == 191 and other == 45


def fixed_segments():
    """Compare direct roots of 2^E against the original lifted-root code."""
    count = 1 << 15
    firsts = [-J+(J+3) % 12, -(J//24)*12+5, 9, (J-11)//12*12+11-12*(count-1)]
    assert all(-J <= first < first+12*(count-1) <= J for first in firsts)
    rows = [bytearray(count) for _ in firsts]
    layers = list(lifts(R, B))
    table = bytes([0, 1, 1]+[0]*253)
    last = 0
    for bits, expected in ((8, 48242), (12, 32623), (16, 24577)):
        stop = (1 << bits)-1
        for p in small_primes(stop):
            if p <= last or p % 8 not in (1, 7):
                continue
            root = int(fmpz(pow(2, E, p)).sqrtmod(p))
            scale = pow(2, R, p)
            for first, marked in zip(firsts, rows):
                for z in (root, -root):
                    i = (z-1-scale*first)*pow(12*scale, -1, p) % p
                    if i < count:
                        marked[i::p] = bytes([1])*((count-1-i)//p+1)
        subset = [row for row in layers if row[0] <= stop]
        for first, marked in zip(firsts, rows):
            reference = screen(0, count, list(progressions(subset, first)))
            assert marked == reference.translate(table)
        assert sum(marked.count(0) for marked in rows) == expected
        print("Fixed segments, bits, counts", bits, [marked.count(0) for marked in rows])
        last = stop


def product(bits, sign):
    """Bound the inverse survival product, including all known mirror primes."""
    value = mertens(arb(2)**bits, sign)
    if bits < 41:
        for p in EXTRA:
            if p > 1 << bits:
                value *= arb(p)/(p-1)
    return value


def sieve_error():
    # At most 19 groups with endpoint log ratios <= 2.
    assert START << 19 >= MAX_BITS
    ratio = mertens(arb(2)**(2*START), 1)/mertens(arb(2)**START, -1)
    mass = arb("0.7")
    assert ratio.log() < mass
    loss = mass**14 * mass.exp() / factorial(14)
    assert 19*loss*(1+loss)**18 < arb("4e-12")
    # Each squarefree product in a group is <= (group ceiling)^14.
    assert 28*MAX_BITS + (1 << START) + len(EXTRA) + 5 < LOW_BITS-200
    assert product(MAX_BITS, 1) < 1 << 24
    print("Group relative loss bound", loss)


def survival(bits, sign):
    if bits == START:
        return arb(1)
    err = sign*arb("5e-12")
    return product(START, sign)/product(bits, -sign)*(1+err)/(1-err)


def rate(bits, sign, low_bits=LOW_BITS):
    """Prime fraction of the surviving integers in one dyadic interval."""
    low = low_bits*arb(2).log()
    denom = low if sign > 0 else E*arb(2).log()
    return product(bits, sign)*(1+sign*3/(20*low))/denom/(1-sign*arb("5e-12"))


def tests(upper):
    trials = int((-arb(2).log()/(1-upper).log()).ceil().unique_fmpz())
    assert (1-upper)**trials <= arb("0.5") < (1-upper)**(trials-1)
    return trials, float(100*(1-(1-upper)**SLOTS)), trials*TEST//YEAR


def finite(pool, slots, kept, prime):
    """Independent binomial comparison after capping the number tested."""
    miss = 1-prime
    value = 1-miss**slots
    for k in range(slots):
        prob = comb(pool, k)*kept**k*(1-kept)**(pool-k)
        value -= prob*(miss**k-miss**slots)
    return value


def finite_controls():
    # Exact exhaustive count for three equally likely outcomes per input.
    from itertools import product as outcomes
    for slots in (1, 3, 5):
        successes = 0
        for row in outcomes((0, 1, 2), repeat=7):
            tested = [value for value in row if value][:slots]
            successes += 2 in tested
        bound = finite(7, slots, arb(2)/3, arb(1)/2)
        assert (bound*3**7).unique_fmpz() == successes


def crossing(slots, bits):
    """Pin the integer crossing using the few labels near the size boundary."""
    edge = isqrt((1 << 55)-(1 << 45))
    count = sum((J-a)//12 - (edge-1-a)//12 + (-edge-a)//12 - (-J-1-a)//12
                for a in COUNTS)
    assert edge == 189719826 and count == 61804
    kept = survival(bits-1, 1)
    common = rate(bits-1, 1, E-10)
    cap = finite(POOL, slots, kept, common)
    cap += count*kept*(rate(bits-1, 1)-common)
    floor = finite(POOL, slots, survival(bits, -1), rate(bits, -1))
    assert cap < arb("0.5") < floor
    budget = YEAR-1000-slots*TEST-(564000 if slots == SLOTS else TEST)
    print("Slots, bits, prior upper, new lower, expected survivors, seconds/input",
          slots, bits, float(cap), float(floor),
          [float(POOL*survival(bits, s)) for s in (-1, 1)], budget/POOL)


def split_count(bits):
    x = arb(2)**bits
    logx = x.log()
    return x/logx*(arb("0.5")-1/(80*logx))-(1 << START)-len(EXTRA)


def budgets():
    assert SLOTS == 13 and (YEAR-1000-TEST)//TEST == 12
    for bits in (24, 32, 40, 64, 80, 85, 128, 1024, 1_000_000):
        print("Bits, expected survivors, tests, 13-test percent cap, whole T4-years",
              bits, [round(float(POOL*survival(bits, s)), 2) for s in (-1, 1)],
              *tests(rate(bits, 1)))
    crossing(13, 9_684_210)
    crossing(12, 10_468_162)
    ops = 260*10**12*YEAR
    assert split_count(70) > 320*10**9*YEAR and split_count(80) > ops
    assert split_count(9_684_210) > arb(2)**9_684_186
    for bits in (40, 64, 70, 80, 85, 128, 1024, 9_684_210):
        print("Bits, log2 lower bound on additional split primes",
              bits, float(split_count(bits).log()/arb(2).log()))
    # Grant two arbitrary ordinary divisibility queries per operation.
    for allowance, bits in ((2*ops, 80), (1 << 79, 85)):
        x = arb(2)**bits
        assert x/x.log()-(1 << START)-len(EXTRA) > allowance
        loss = allowance*(arb(2)**-160 + 24*arb(2)**-LOW_BITS)
        assert loss*product(bits, 1)/(3*(1-arb("5e-12"))) < arb(2)**-65
        print("Adaptive queries, free cutoff, trials, percent cap, T4-years",
              allowance, bits, *tests(rate(bits, 1)/(1-arb(2)**-65)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    mirror_check()
    fixed_segments()
    sieve_error()
    finite_controls()
    budgets()
    print("CPU seconds", round(process_time()-start, 4))
