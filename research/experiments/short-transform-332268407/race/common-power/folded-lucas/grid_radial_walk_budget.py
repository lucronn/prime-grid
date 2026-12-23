"""Check adaptive congruence and dense-residue budgets for a fixed walk schedule."""
from collections import defaultdict
from itertools import combinations
from math import comb, gcd, isqrt, lcm, prod

from flint import arb, ctx, fmpz

from grid_radial_common_budget import BANDWIDTH, MODULUS_BITS, WIDTH, YEAR
from grid_radial_common_density import BATCHES, CAP, N
from grid_radial_forecast import END, sieve_factors
from grid_radial_order_tree import BITS, LEAVES
from grid_radial_screen import LIMIT, choose_rows
from grid_radial_walk import HALF, saved_step
from grid_strip_holdout import small_primes


STEP_BITS = 110_852_886
SPAN = N - STEP_BITS + 6
MIN_BITS = SPAN - HALF.bit_length()
DROP = 100
PAIR_BITS = 4096
AVAILABLE = 8*BANDWIDTH*YEAR


def fixed_inputs():
    """Check both saved hashes and reconstruct q without accessing the initial Z."""
    q = saved_step()
    rows = choose_rows()
    assert q.bit_length() == STEP_BITS and q.gcd(HALF) == 1
    assert len(set(rows)) == BATCHES == 62 and WIDTH*BATCHES == 57_074_844
    assert HALF.bit_length() == 94_026 and CAP == 2**35
    # R' > 255X/(2q) - qP > 64X/q, giving lower bounds for R' and M.
    assert 2*STEP_BITS + HALF.bit_length() + 1 < N
    assert SPAN == 221_339_930 and MIN_BITS == 221_245_904
    print("Step bits, distinct rows, log2 lower bounds for R' and M",
          STEP_BITS, len(set(rows)), SPAN, MIN_BITS)


def sharing():
    """Charge all 62 intervals and every unordered pair of original addresses."""
    two = arb(2)
    delta_bits = N + 81
    assert 2*CAP.bit_length() + 9 <= 81
    # Bound log sigma_{-0.9} by summing 1/(p^0.9-1). Split the first
    # power from the tail, then integrate over all integers up to 2^28.
    z = two**28
    small = 10*(z**arb("0.1") - 1) + arb("1.25")/(1 - two**arb("-0.9"))
    large = arb(delta_bits)/(28*(z**arb("0.9") - 1))
    sigma_bits = (small + large)/two.log()
    rankin = two**(sigma_bits - arb("0.1")*PAIR_BITS)
    endpoints = two**(1 + arb(delta_bits)/2 - MIN_BITS)
    failure = BATCHES*comb(WIDTH*BATCHES, 2)*(rankin + endpoints)
    assert sigma_bits < arb("90.378") and endpoints < two**-55_000_000
    assert failure < two**-262
    print("Log2 sigma upper, log2 divisor endpoint upper, log2 all-pair risk",
          sigma_bits, endpoints.log()/two.log(), failure.log()/two.log())
    return failure


def capacity(writes, overlap):
    """First prefix whose total guaranteed writes would exceed one year."""
    count = 0
    while True:
        size = count + 1
        width = size*N - overlap*comb(size, 2)
        assert N > overlap*count
        if width*writes > AVAILABLE:
            return count
        count = size


def periods():
    """Wheel bit lengths and upper bounds for (2T)/phi(2T)."""
    current, survival, _, _ = sieve_factors()
    yield LIMIT, HALF.bit_length(), current
    for x in (2**18, 2**20):
        ratio = prod(arb(p)/(p - 1) for p in small_primes(x))
        yield x, fmpz.primorial_ui(x).bit_length() - 1, ratio
    bits = fmpz.primorial_ui(END).bit_length() - 1
    assert bits == 144_251_802 and END == 100_000_000
    extended = current/survival
    yield END, bits, extended
    slack = MODULUS_BITS + 1 - bits
    assert slack == 5_748_199
    yield "adaptive", MODULUS_BITS, extended*(slack*arb(2).log()/((END - 1)*arb(END).log())).exp()


def selection(gcd_failure):
    two = arb(2)
    assert 36 + STEP_BITS + MODULUS_BITS < N
    unit_loss = BATCHES*LEAVES*two**(1 - BITS)
    short = BATCHES*two**(-DROP)
    assert unit_loss < two**-487 and short < two**-94
    assert 2*LEAVES/(two**(BITS - 1) - 1) < two**-492
    depths = (N - 64, STEP_BITS - 2 - 64)
    products = [capacity(depth, 0) for depth in depths]
    lcms = [capacity(depth, PAIR_BITS) for depth in depths]
    assert products == [731, 2192] and lcms == [734, 2222]
    print("Paid writes, product capacities, lcm capacities", depths, products, lcms)
    for name, bits, ratio in periods():
        lifts = SPAN - DROP - bits
        assert lifts >= 71_339_830
        rho = 2*ratio*(1 + two**-492)/(lifts*two.log())
        # Before conditioning all events include any nonunit outcomes.
        required = ((1 - unit_loss)/2 - short)/rho
        minimum = int(required.ceil().unique_fmpz())
        assert minimum - 1 < required < minimum
        print("Cutoff, period bits, lift exponent, rho, minimum", name, bits, lifts, rho, minimum)
        for counts, exception in ((products, short), (lcms, short + gcd_failure)):
            annual = [(count*rho + exception)/(1 - unit_loss) for count in counts]
            print("Annual percentage bounds", *(100*value for value in annual))


def controls():
    """Exhaustively check one wrapped example, including adaptive transcripts."""
    q, step, length = 7, 15, 280
    offsets = (0, 1, 2, 4)
    shifts = (0, 14, 200, 200)
    groups = defaultdict(list)
    starts = sorted({0, length, *(length - s for s in shifts)})
    actual = events = 0
    for lo, hi in zip(starts[:-1], starts[1:], strict=True):
        factors = {}
        for z in range(lo, hi):
            ks = [1000 + c + step*((z + s) % length)
                  for c, s in zip(offsets, shifts, strict=True)]
            modulus = 10 if ks[0] % 2 else 35
            groups[lo, ks[0] % 6, modulus, ks[1] % modulus].append(z)
            labels = [(i, a, 1 + 2*q*a*k) for i, k in enumerate(ks) for a in (1, 2, 3, 5)]
            for (i, a, x), (j, b, y) in combinations(labels, 2):
                delta = abs(b - a + 2*q*a*b*(ks[i] - ks[j]))
                assert delta and delta == abs(b*x - a*y)
                if gcd(x*y, step) != 1:
                    continue
                key = (i, a, j, b)
                if key not in factors:
                    factors[key] = delta, []
                assert factors[key][0] == delta
                factors[key][1].append(gcd(x, y))
        for delta, hits in factors.values():
            actual += sum(g >= 11 for g in hits)
            divisors = {v for d in range(1, isqrt(delta) + 1) if delta % d == 0
                        for v in (d, delta//d) if v >= 11 and gcd(v, step) == 1}
            for divisor in divisors:
                count = sum(g % divisor == 0 for g in hits)
                assert count <= (hi - lo - 1)//divisor + 1
                events += count
    for (lo, _, modulus, _), values in groups.items():
        stride = lcm(step, 6, modulus)//step
        hi = starts[starts.index(lo) + 1]
        assert values == list(range(lo + (values[0] - lo) % stride, hi, stride))
    assert 0 < actual <= events
    print("Toy intervals, transcripts, large gcds, divisor incidences",
          len(starts) - 1, len(groups), actual, events)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    controls()
    fixed_inputs()
    selection(sharing())
