"""Check a probability bound for transferring all lower-power labels across a grid."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations, product


def column(q):
    """Three products u, v, uv from two independent uniform squares at N=4."""
    residues = {i*i % q for i in range(1, q)}
    law = Counter()
    for u, v in product(residues, repeat=2):
        flags = []
        good = 0
        for i, z in enumerate((u, v, u*v)):
            c = 4*z**4 % q
            pilots = [n for n in (1, 2) if pow(c, n, q) == q-1]
            target = pow(c, 4, q)
            assert len(pilots) <= 1 and (not pilots or target == 1)
            flags.append(sum(pilots))
            good |= (target != q-1) << i
        law[good, tuple(flags)] += 1
    total = len(residues)**2
    assert law.total() == total
    t = (q-1)//32
    for i in range(3):
        lost = sum(a for (mask, _), a in law.items() if not (mask >> i & 1))
        pilot = sum(a for (_, flags), a in law.items() if flags[i])
        assert max(lost, pilot)*t <= total
        for j in range(3):
            both = sum(a for (mask, flags), a in law.items()
                       if not (mask >> i & 1) and flags[j])
            assert both*t*t <= total*(i != j)
    return law


def margins(law):
    left, right = Counter(), Counter()
    for (mask, flags), count in law.items():
        left[mask] += count
        right[flags] += count
    return left, right


def independent(law):
    a, b = margins(law)
    return {(i, j): x*y for i, x in a.items() for j, y in b.items()}


def combine(laws, replace):
    # Three independent terminal indicators with probabilities 1/2, 2/3 and 1/3.
    result = Counter()
    for i, j, k in product(range(2), range(3), range(3)):
        mask = i + 2*(j < 2) + 4*(k == 0)
        result[mask, ()] += 1
    for index, law in enumerate(laws):
        next_law = Counter()
        for (mask, obs), weight in (independent(law) if index < replace else law).items():
            for (current, history), count in result.items():
                next_law[mask & current, history+(obs,)] += count*weight
        result = next_law
    return result


def tv(a, b):
    m, n = a.total(), b.total()
    return F(sum(abs(a[k]*n-b[k]*m) for k in a.keys() | b.keys()), 2*m*n)


def optimal(law, slots):
    # For each transcript take the subset covering the most winning outcomes.
    choices = [sum(1 << i for i in subset) for subset in combinations(range(3), slots)]
    observations = margins(law)[1]
    count = sum(max(sum(law[w, obs] for w in range(8) if w & chosen)
                    for chosen in choices) for obs in observations)
    return F(count, law.total())


def finite_checks():
    tests = 0
    # The first pair has no visible flags. The last has informative flags at both primes.
    for primes in ((97, 193), (97, 257), (193, 257), (257, 577)):
        laws = [column(q) for q in primes]
        original, step, copied = (combine(laws, n) for n in range(3))
        independent_joint = Counter(independent(original))
        assert tv(copied, independent_joint) == 0
        delta = tv(original, copied)
        assert (delta == 0) == (primes == (97, 193))
        for k in (1, 2):
            gain = optimal(original, k)-optimal(copied, k)
            assert 0 <= gain <= delta
            print("Small gates, slots, observed TV, optimal gain", primes, k, delta, gain)
        for index, (before, after) in enumerate(((original, step), (step, copied))):
            outside = combine([laws[1-index]], int(index == 1))
            average = F(0)
            for present, count in margins(outside)[0].items():
                local = Counter()
                for (mask, obs), value in laws[index].items():
                    local[present & mask, obs] += value
                killed, flags = margins(local)
                joint = sum(a for (win, f), a in local.items() if win != present and any(f))
                m = local.total()
                product_count = (m-killed[present])*(m-flags[0, 0, 0])
                bound = 2*F(joint*m+product_count, m*m)
                distance = tv(local, Counter(independent(local)))
                t = (primes[index]-1)//32
                assert distance <= bound <= F(2*present.bit_count()*5, t*t)
                average += count*distance/outside.total()
                tests += 1
            assert tv(before, after) <= average
        assert delta <= tv(original, step)+tv(step, copied)
    print("Local conditioned checks", tests)


def prize_scale():
    m, k = 4_093_353, 1_565_000
    windows = 356_472_542_425
    assert (windows-1)**16 < 1 << (1350-46*16) <= windows**16
    t = windows << 22
    assert t > 149*10**16
    low, high = F(44, 10**8), F(46, 10**8)
    delta = 2*(256*(m-1)+m)*m*high/(t-1)
    pair_error = F(256, t-1)
    # Any fixed list differs from independent replacement by at most pair_error.
    # Bernoulli's inequality gives (1 - high)^k >= 1 - k*high.
    marginal = low*(1-k*high)
    assert delta + 2*pair_error < marginal
    assert k*delta < F("0.0042")
    with localcontext() as context:
        context.prec = 60
        h = Decimal("4.6e-7")
        by_column = 2*h*m*(m-1)*256/(t-1) + 2*h*m*m/(t-1)
        assert abs(F(by_column)-delta) < F(1, 10**60)
        added = (1-h)**k*Decimal("4.4e-7")
        assert F(added) > marginal
        print("Cutoff t, TV bound and maximum change in mean test count", t, by_column, k*by_column)
        print("Fixed-list error, one-job rational floor, sharper floor, fraction used",
              float(pair_error), float(marginal), added, float((delta+2*pair_error)/F(added)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable probability checks")
    finite_checks()
    prize_scale()
