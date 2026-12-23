"""Bound the discovery advantage of separate summaries of the odd seed columns."""

from math import comb

from flint import arb, ctx

from gfn_shift_four import axis, grid


POOL = 3_129_803
K = 13 * 2**56
WEIGHT = 13
ORDER = 13


def inventory():
    """Check the exponent bounds without generating the 5.76 million products."""
    limits = (
        (237377, 247389, "c98cbd4f9399fef0f03897715e61960b2a0b8e19a1595a6b38704109ad450067"),
        (219468, 228725, "e7f94c6abccefc732f30178f96856263cd828d8bf22699f39e92eee942f4a9d9"),
    )
    weights, seeds = [], set()
    for lo, hi, expected in limits:
        keys, rows = axis(lo, hi)
        assert grid.digest(keys) == expected
        odd = [tuple(p for p in row if p != 2) for row in rows]
        assert all(odd) and max(row.count(p) for row in odd for p in row) == 5
        weights.append(max(map(len, odd)))
        seeds.update(p for row in odd for p in row)
    assert len(seeds) == 304 and weights == [7, 6] and sum(weights) == WEIGHT
    # An equal primitive odd vector forces equality of products in this strip.
    assert limits[0][1]*limits[1][1] < 2*limits[0][0]*limits[1][0]
    print("Odd seeds, axis weights", len(seeds), weights)


def divergence(r, bits):
    weight = WEIGHT*r
    return weight*bits*arb(2).log()/(K-weight) + arb(weight**2)/(4*(K-weight-1))


def factor(r):
    return (arb(256*comb(r, 2))/(K-r-1)).exp()


def correction(jobs, upper, bits):
    """Odd Bonferroni truncation against the even control, with two event bounds."""
    assert 0 <= jobs <= POOL and ORDER % 2 == 1
    total = arb(0)
    for r in range(1, min(ORDER, jobs)+1):
        count = comb(POOL, r)
        fraction = arb(comb(jobs, r))/count
        cost = divergence(r, bits)
        pinsker = (cost/2).sqrt()
        rare = (2*fraction*cost).sqrt()+2*cost
        assert pinsker < rare or rare < pinsker
        drift = min(pinsker, rare)
        if r == ORDER:
            drift += fraction
        total += count * upper**r * factor(r) * drift
    return total


def all_orders(jobs, upper, bits):
    """Direct bound by summing the exponential series through every subset size."""
    weight = WEIGHT*POOL
    cost = WEIGHT*bits*arb(2).log()/(K-weight) + arb(WEIGHT**2)/(4*(K-weight-1))
    full = POOL*upper
    partial = (arb(POOL)*jobs).sqrt()*upper
    first = (cost/2).sqrt()*full*full.exp()
    second = (2*cost).sqrt()*partial*partial.exp()+2*cost*full*(1+full)*full.exp()
    return factor(POOL)*min(first, second)


def cutoff(upper, bits):
    """Smallest trial count for which the optimistic score ceiling allows half."""
    def ceiling(t):
        base = 1-(1-upper)**t+arb(256)/(K-1)
        return base+correction(t, upper, bits)

    low, high = 0, POOL
    while high-low > 1:
        mid = (low+high)//2
        value = ceiling(mid)
        if value < arb("0.5"):
            low = mid
        else:
            assert value > arb("0.5")
            high = mid
    assert ceiling(low) < arb("0.5") < ceiling(high)
    return high


def replace_summaries(upper, lower, quota, bits):
    """Append unused primaries to the independent control to recover the entire gain."""
    gap = correction(quota, upper, bits)+arb(512)/(K-1)
    miss = (1-upper)**quota
    assert 0 < gap < miss
    count = int(((1-gap/miss).log()/(1-lower).log()).ceil().unique_fmpz())
    assert miss*(1-(1-lower)**(count-1)) < gap < miss*(1-(1-lower)**count)
    return count


def required_bits(upper, jobs):
    """One target at a time, using binary KL before the union bound."""
    hit = arb("0.5")/(POOL*upper)
    selected = arb(jobs)/POOL
    assert 0 < selected < hit < 1
    d = hit*(hit/selected).log() + (1-hit)*((1-hit)/(1-selected)).log()
    bound = (d-divergence(1, 0))*(K-WEIGHT)/(WEIGHT*arb(2).log())
    bits = int(bound.ceil().unique_fmpz())
    assert divergence(1, bits-1) < d < divergence(1, bits)
    print("Jobs, necessary log alphabet, nats", jobs, bits, d.str(15))


def campaign(density, quota):
    numerator = arb("1.781072417990198")*79*arb(density)
    exposure = arb(".11846039550956")+arb(1)/(2*(2**55-1))
    upper = numerator*exposure.exp()/332_192_807
    lower = numerator/333_192_839
    attempt = 332_192_433*arb(".00648008869930816857")
    year = 31_557_600
    assert 14*attempt < year < 15*attempt
    print("Density, best and least conditional marginals", density, upper.str(15), lower.str(15))
    for jobs in (14, 13):
        required_bits(upper, jobs)
    for bits in (16, 64, 2**20, 2**33):
        for jobs in (14, 13, quota):
            finite = correction(jobs, upper, bits)
            whole = all_orders(jobs, upper, bits)
            old = 1-(1-upper)**jobs+arb(256)/(K-1)
            floor = 1-(1-lower)**jobs-arb(256)/(K-1)
            if jobs == quota:
                assert finite < arb(".001")
            elif bits <= 2**20:
                assert finite < arb(".005")*floor
            print("Bits, jobs, finite, series, finite ceiling", bits, jobs,
                  *(v.str(12) for v in (finite, whole, old+finite)))
        count = cutoff(upper, bits)
        print("First allowed count and minimum T4-years including replay", count,
              ((count+1)*attempt/year).str(14))
        print("Sufficient extra trials on independent summaries",
              replace_summaries(upper, lower, quota, bits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable bound and interval checks")
    ctx.prec = 224
    inventory()
    campaign("1", 1_562_424)
    campaign(".99", 1_578_221)
