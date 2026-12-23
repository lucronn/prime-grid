"""Weighted arithmetic segments, short layers and power-law selection on norm points."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

from gfn_aligned_supply import prime_flags
from gfn_theta_line_circle_plantlines import norm
from gfn_theta_line_lift_price import DAY, TARIFF, YEAR
from gfn_theta_line_linear import BITS


SUPPLY = 5_600_000
COST = 2*TARIFF*(2*BITS-112_000_000)


def rise(profile):
    return sum(max(0, value-prev) for prev, value in zip([0]+profile, profile))


def layers(profile):
    """Superlevel intervals as (left, open right, height increment)."""
    previous = 0
    for value in sorted(set(profile)-{0}):
        start = None
        for i, weight in enumerate(profile+[0]):
            if weight >= value and start is None:
                start = i
            if weight < value and start is not None:
                yield start, i, value-previous
                start = None
        previous = value


def stack_runs(profile):
    """Start a batch on every rise and close the most recent mass first."""
    active = []
    previous = 0
    for i, value in enumerate(profile+[0]):
        if value > previous:
            active.append((i, value-previous))
        missing = previous-value
        while missing > 0:
            start, weight = active.pop()
            used = min(weight, missing)
            yield start, i, used
            if used < weight:
                active.append((start, weight-used))
            missing -= used
        previous = value
    assert not active


def profiles():
    cases = pieces = missing = short = 0
    for row in product(range(3), repeat=7):
        w = list(row)
        mass = sum(w)
        cost = rise(w)
        assert 2*cost == w[0]+w[-1]+sum(abs(a-b) for a, b in zip(w, w[1:]))
        missing += cost > sum(max(0, b-a) for a, b in zip(w, w[1:]))
        for method in (layers, stack_runs):
            intervals = list(method(w))
            assert sum(v for _, _, v in intervals) == cost
            restored = [sum(v for i, j, v in intervals if i <= k < j) for k in range(len(w))]
            assert restored == w
            assert sum((j-i)*v for i, j, v in intervals) == mass
            pieces += len(intervals)
        # Artificial binary labels to check the additive inequality at all run lengths.
        for mask in (0b0101010, 0b1100101, 0b1000000):
            hits = [(mask >> j) & 1 for j in range(len(w))]
            excess = max(sum(3*v-1 for v in hits[i:j])
                         for i in range(len(w)) for j in range(i+1, len(w)+1))
            assert 3*sum(wt*hit for wt, hit in zip(w, hits)) <= mass+excess*cost
            short += 3*sum(wt*hit for wt, hit in zip(w, hits)) > mass
        cases += 1
    assert missing and short
    print("Profiles, interval pieces, missing-boundary and dropped-error failures",
          cases, pieces, missing, short)


def rows():
    # Distinct classes modulo 48 separate the two wheels. Track repeated levels.
    flags = prime_flags(80_000)
    primes = [p for p, yes in enumerate(flags) if yes]
    seen = set()
    total = kept = prime_count = overlap = stride_gain = weighted = 0
    for step, first, size in ((48, 41, 187), (480, 401, 119)):
        start = next(a for a in range(1, step+1) if norm(a, 2) % step == first)
        values = [norm(start+step*(j+4), 2) for j in range(size)]
        assert all(n % step == first and n < len(flags)**2 for n in values)
        labels = [all(n % p for p in primes if p*p <= n) for n in values]
        survivors = [j for j, n in enumerate(values)
                     if gcd(n, 7*11*17*23*29*31) == 1]
        assert all(j in survivors for j, prime in enumerate(labels) if prime)
        total += size
        kept += len(survivors)
        prime_count += sum(labels)
        seen.update(values)
        # A mixed-stride score on the survivor set, keeping overlaps additive.
        weights = dict.fromkeys(survivors, 0)
        numerator = mass = starts = 0
        for stride, residue, center, radius in ((1, 0, 11, 9), (2, 1, 3, 4),
                                               (5, 1, 6, 5), (7, 0, 2, 3)):
            ids = [j for j in survivors if j % stride == residue]
            score = [max(0, radius-abs(k-center)) for k in range(len(ids))]
            assert rise(score) == max(score)
            for left, right, amount in layers(score):
                run = ids[left:right]
                raw = range(run[0], run[-1]+1, stride)
                assert [j for j in raw if j in weights] == run
                starts += amount
                numerator += amount*sum(labels[j] for j in run)
                mass += len(run)*amount
            for j, weight in zip(ids, score):
                overlap += weight > 0 and weights[j] > 0
                weights[j] += weight
        assert numerator == sum(weights[j]*labels[j] for j in survivors)
        assert mass == sum(weights.values()) and mass > starts
        weighted += numerator
        comb = [int(j % 2 == 1) for j in survivors]
        stride_gain += rise(comb) > 1 and rise([1 for j in survivors if j % 2]) == 1
        print("Wheel step, survivors, primes, weighted hits, mass, starts",
              step, len(survivors), sum(labels), numerator, mass, starts)
    assert weighted and overlap and stride_gain == 2 and total == len(seen)
    print("Slots, distinct integers, kept, primes, overlaps", total, len(seen), kept, prime_count, overlap)


def start_bits(menu):
    return 16*(menu+8) if menu else 384


def cap(bits, menu):
    assert start_bits(menu) <= bits <= 166_096_419
    sigma = D(".991")*25/(menu+8) if menu else D(1)
    z = (bits-8)//2
    loss = 15*(menu+2) if menu else 216
    assert loss-bits <= -120 and 2*z <= bits-8
    denominator = D(".0224")*D(".808")*D(".99998")*sigma*(z+D("1.5"))
    return (1+D(1)/256+D(2)**-120)/denominator


def panel():
    target = 1-1/D(2).sqrt()
    assert 171_789_859-166_096_418-2 > SUPPLY+8
    assert 332_192_808-10 > 2*160_403_000
    assert 75*DAY+3*COST < YEAR < 75*DAY+4*COST
    for b in [0, *range(25, 513)]:
        h = start_bits(b)
        coupled = 18*(b+8)+4 if b else 450
        assert cap(h, b) < target and 2*cap(coupled, b) < D(".499")
    for menu in (0, 80):
        for h in (start_bits(menu), 2048, 100_000, SUPPLY):
            p = cap(h, menu)
            bad = (target-p)/(1-p)
            print("Menu, effective length bits, prime ceiling, minimum short-layer mass",
                  menu, h, round(p, 12), round(bad, 12))


def prefix_mass(bits, exponent, end):
    """Upper probability of a layer shorter than 2^bits under j^(-exponent)."""
    assert 1 <= exponent and bits <= end
    delta = exponent-1
    if delta == 0:
        residual = D(2)**(-bits) if bits < 384 else D("1e-100")
        return (bits+residual/D(2).ln())/end
    def fall(k):
        x = k*D(2).ln()*delta
        return 1-(-x).exp() if x < 110 else D(1)
    # At the physical sizes the omitted power is <2^-384. Tiny checks retain it.
    remainder = D(2)**(-bits*exponent) if bits < 384 else D("1e-100")
    numerator = exponent*fall(bits)+delta*remainder
    return min(D(1), (numerator+D("1e-44"))/(fall(end)-D("1e-44")))


def prefix_checks():
    cases = 0
    for end in (4, 6, 9):
        for exponent in (D(1), D("1.0001"), D("1.01"), D(2)):
            scores = [D(j)**(-exponent) for j in range(1, 2**end+1)]
            total = sum(scores)
            for bits in range(1, end+1):
                t = 2**bits
                actual = sum(scores[:t-1])-(t-1)*scores[t-1]
                by_layers = sum(j*(scores[j-1]-scores[j]) for j in range(1, t))
                assert abs(actual-by_layers) < D("1e-50")
                assert actual/total <= prefix_mass(bits, exponent, end)
                cases += 1
    print("Small prefix identities", cases)


def bands(menu):
    h = start_bits(menu)
    previous = D(1)
    while True:
        upper = cap(h, menu)
        yield h, previous-upper
        previous = upper
        if h == SUPPLY:
            return
        h = min(SUPPLY, h+h//16)


def power_scores():
    target = 1-1/D(2).sqrt()
    for menu in (0, 80):
        steps = list(bands(menu))
        for s in ("1", "1.00001", "1.0001", "1.001", "1.01"):
            upper = cap(SUPPLY, menu)+sum(
                drop*prefix_mass(h, D(s), SUPPLY) for h, drop in steps)
            upper = min(D(1), upper+D("1e-33"))
            if upper == 1:
                print("Power ceiling trivial", menu, s)
                continue
            necessary = int((-D(2).ln()/(1-upper).ln()).to_integral_value(rounding=ROUND_CEILING))
            assert (1-upper)**necessary <= D(".5") < (1-upper)**(necessary-1)
            price = (75*DAY+(necessary+1)*COST)/YEAR
            print("Power, menu, bands, probability bound, rules out two, draws, T4-years",
                  s, menu, len(steps), round(upper, 12), upper < target, necessary, round(price, 6))


if __name__ == "__main__":
    profiles()
    rows()
    with localcontext() as ctx:
        ctx.prec = 60
        panel()
        prefix_checks()
        power_scores()
