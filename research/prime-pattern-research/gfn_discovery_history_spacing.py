"""Sharp fixed-inventory bounds for equal-probability candidate selection."""

from fractions import Fraction as F
from math import ceil, comb

from flint import arb, ctx


def miss(size, jobs, hits):
    return F(comb(size-jobs, hits), comb(size, hits))


def boundary(size, jobs, mean, target=F(1, 2)):
    """Match or exceed the uniform hit probability, which is at least target."""
    r = F(jobs, size)
    d = miss(size, jobs, 2)
    u = 1-d
    assert jobs >= 2 and mean*r >= target and mean*u < 2*target
    one = (2*target-mean*u)/(2*r-u)
    two = (mean-one)/2
    assert one*r+two*u == target and one > 0 and two >= 0
    return r-d*two/one, one, two


def cyclic_coverage(size, jobs, flags):
    subset = (1 << jobs)-1
    count = 0
    for _ in range(size):
        count += bool(subset & flags)
        flags = (flags >> 1) | ((flags & 1) << (size-1))
    return F(count, size)


def finite_checks():
    placements = laws = equalities = 0
    for size in range(3, 11):
        for jobs in range(ceil(size/2), size):
            r = F(jobs, size)
            u = 1-miss(size, jobs, 2)
            total = [F(0)]*(size+1)
            for mask in range(1 << size):
                hits = mask.bit_count()
                hit_rate = cyclic_coverage(size, jobs, mask)
                assert hit_rate <= min(1, hits*r)
                if hits == 1:
                    assert hit_rate == r
                total[hits] += hit_rate
                placements += 1
            for h in range(1, size+1):
                uniform = total[h]/comb(size, h)
                assert uniform == 1-miss(size, jobs, h)
                if h >= 2:
                    assert u <= uniform <= h*u/2
            # Exhaust mixtures of up to three hit counts on a 1/12 grid.
            for h in range(2, size+1):
                for single in range(1, 13):
                    for multi in range(13-single):
                        p, q = F(single, 12), F(multi, 12)
                        mean = p+h*q
                        target = p*r+q*(1-miss(size, jobs, h))
                        if mean*u >= 2*target:
                            continue
                        required, one, two = boundary(size, jobs, mean, target)
                        assert one <= p and q <= two
                        assert required <= (target-q)/p
                        laws += 1
                        if h == 2 and required >= F(ceil(size/2), size):
                            pair = 1 | (1 << (size//2))
                            k = ceil(required*size)
                            assert p*cyclic_coverage(size, k, 1)+q*cyclic_coverage(size, k, pair) >= target
                            assert p*F(k-1, size)+q < target
                            equalities += 1
    print("Placements, mixtures, attained integer bounds", placements, laws, equalities)


def variable_supply(jobs, density, mean):
    """Enclose the saving for random inventory with the specified moment bounds."""
    low, high = 1_673_666, 1_777_756
    count = 3_129_803
    sigma = 890
    assert F(".253")*count < sigma**2
    assert F(".5347514805")*count > low
    removal = (1-2*arb(".015386471596"))*(1-(-arb("1.062268191059")/2).exp())
    assert removal > arb(".39938181")
    earlier = arb(count)*(1-arb(".39938181"))
    log_mass = arb(".09674630136322")+arb(".00760143881745")+arb(".00878699945115")
    loss = 24_045
    assert max(7_200_000*F(".002452"), 11_520_000*F(".002046745514357"),
               11_520_000*F(".00208715416429")) < loss
    assert loss+(earlier-loss)*(-log_mass/2).exp() < high
    assert earlier*arb("1.781072417990198")*79*arb(density)/332192807 < arb(mean)
    mu = F(mean)
    bounds = []
    for left in range(low, high, 1000):
        right = min(left+1000, high)
        pair_hit = 1-miss(left, jobs, 2)
        assert jobs < left and 2*left <= 3*jobs and 3*pair_hit >= 2
        one = (1-mu*pair_hit-F(sigma, left))/(2*F(jobs, left)-pair_hit)
        effective = one-F(sigma**2, (left-jobs)**2)-F(sigma, 2*right)
        assert 0 < effective <= one <= mu
        advantage = (1-F(jobs, right))**2*(mu-one)/2+F(4*sigma, 27*jobs)
        bounds.append((right*advantage/effective, left, right))
    limit, left, right = max(bounds)
    saved = int(limit)
    print("Variable inventory, mean cap, worst interval, limit, saved, percent",
          mean, left, right, float(limit), saved, 100*saved/jobs)


def study():
    size = 1_673_666
    for jobs, density, cap in ((1_562_424, "1", ".798058"),
                              (1_578_221, ".99", ".790077")):
        # Outward rounding of the upper marginal in gfn_discovery_neighbors.md.
        log_ratio = arb(".11846039550956")+arb(1)/(2*((1 << 55)-1))
        bound = arb("1.781072417990198")*79*arb(density)*log_ratio.exp()/332192807
        assert size*bound < arb(cap)
        required, p1, p2 = boundary(size, jobs, F(cap))
        minimum = ceil(size*required)
        assert p1+p2 <= 1 and size//2 < minimum <= jobs
        assert p1*F(minimum-1, size)+p2 < F(1, 2) <= p1*F(minimum, size)+p2
        print("Jobs, conditional mean cap, pair miss", jobs, (size*bound).str(15),
              float(miss(size, jobs, 2)))
        print("Singleton, pair, necessary inclusion", *(float(v) for v in (p1, p2, required)))
        print("Minimum, maximum saved, percent, ratio", minimum, jobs-minimum,
              100*(jobs-minimum)/jobs, jobs/minimum)
        for k in (jobs*9//10, jobs//2, 14):
            print("Jobs, minimum singleton lift over uniform", k, float(required*size/k))
        # With the mean constraint removed, pair-only labels evade the time conclusion.
        pair_prob = F(1, 2)/(1-miss(size, jobs, 2))
        assert 2*pair_prob > 1 and pair_prob > F(1, 2)
        print("Pair-only probability, equal-inclusion quota for a guaranteed pair hit",
              float(pair_prob), ceil(size/2))
        for available in (1_600_000, 1_800_000, 2_000_000):
            mean = F(cap)*available/size
            a, one, two = boundary(available, jobs, mean)
            assert one+two <= 1 and a >= F(1, 2)
            print("Inventory, minimum fair quota, maximum percent saved", available,
                  ceil(available*a), 100*(jobs-ceil(available*a))/jobs)
        variable_supply(jobs, density, ".796222" if density == "1" else ".788260")
    variable_supply(1_562_424, "1.05", ".836033")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable coverage assertions")
    with ctx.workprec(160):
        finite_checks()
        study()
