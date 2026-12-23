"""Shared-origin prefix search. Rational certificates and small dependence controls."""

from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

from prime_norm_half_aliasloss import TWIN, large_sieve
from prime_norm_half_lottery_stride_replay import choose
from prime_norm_half_rounds import EXTRA, K_BITS, L, LOSS, PAIR, U, V


SCALE = 10**24
WIDTHS = tuple(1 << k for k in range(22, -1, -1))
CROSS = PAIR*(1+F(1, 2**25))/L**2


def up_root(value):
    assert value >= 0
    scaled = value*SCALE**2
    floor = isqrt(scaled.numerator//scaled.denominator)
    return F(floor+1, SCALE) if floor**2 < scaled else F(floor, SCALE)


def down(value):
    return F(value.numerator*SCALE//value.denominator, SCALE)


def up(value):
    return -down(-value)


def moments(bits, width, translated):
    """Bounds for one odd event and the mean prime count across origins."""
    choices = 2**bits
    x = width*U/L
    y = width*V/L
    within = width*(width-1)*PAIR/L**2
    if translated:
        second = y/choices+within+width*(1-F(1, choices))*TWIN
    else:
        second = y/choices+width*(width-F(1, choices))*CROSS
    return x, y, x-within, up_root(second-x*x)


def covariance_charge(lower, center, excess, y, sigma):
    if not center:
        assert not lower and not excess
        return F(0)
    assert 0 < lower < center
    root = (excess+up_root(excess**2+4*center*lower))/2
    assert (1-y)**2*lower*(center-lower) > (sigma*center)**2
    return sigma*up_root(root**2-lower**2)


def certificate(bits, translated=False):
    """Three stand-alone bounds and their valid stepwise maximum."""
    simple = envelope = covariance = combined = F(0)
    center = excess = slots = 0
    rows = []
    for width in WIDTHS:
        slots += width
        x, y, odd, sigma = moments(bits, width, translated)
        positive = (sigma+y-x)/2
        debit = center*positive+excess*sigma
        simple = down((1-x)*simple+odd-(positive if center else 0))
        envelope = down((1-x)*envelope+odd-debit)
        covariance = down((1-y)*covariance+odd
                          -covariance_charge(covariance, center, excess, y, sigma))
        combined = down(odd+max((1-x)*combined-debit,
                                (1-y)*combined
                                -covariance_charge(combined, center, excess, y, sigma)))
        center = up(center+(1-center)*x)
        excess = up((1-x)*excess+sigma)
        loss = LOSS+slots*EXTRA/L
        assert combined >= max(envelope, covariance)
        rows.append(tuple(v-loss for v in (simple, envelope, covariance, combined)))
    return rows


def nested(bits, translated, cutoff, disjoint=False):
    """Charge overlapping sets of origins jointly, using their exact common slots."""
    choices = 2**bits
    widths = WIDTHS[:cutoff]
    base = drift = center = F(0)
    errors = []
    for width in widths:
        x, y, odd, sigma = moments(bits, width, translated)
        base = (1-x)*base+odd
        drift = (1-x)*drift+center*(y-x)
        center += (1-center)*x
        errors.append((x, sigma))

    # Accumulate the second moment of the weighted sum of later errors.
    # A later rectangle is contained in the current one or has separate origins.
    cross = PAIR/L**2 if translated else CROSS
    diagonal = (V/L-cross)/choices
    if translated:
        diagonal += (1-F(1, choices))*(TWIN-cross)
    shared = diagonal
    if disjoint:
        shared = TWIN-cross if translated else 0
    quadratic = cross-(U/L)**2
    assert min(diagonal, quadratic) > 0
    weight = variance = debit = F(0)
    tail = F(1)
    for width, (x, sigma) in reversed(list(zip(widths, errors))):
        debit += tail*(x/2+sigma)*up_root(variance)
        variance += (diagonal+width*quadratic)*width/(1-x)**2
        variance += 2*(shared+width*quadratic)*weight/(1-x)
        weight += width/(1-x)
        tail *= 1-x
    return base-drift-debit-LOSS-sum(widths)*EXTRA/L


def shorter(bits, translated):
    """Grant success on any nonempty arm in the 22-bit schedule."""
    upper = 0
    for width in WIDTHS[1:]:
        x, y, _, sigma = moments(bits, width, translated)
        upper = up((1-x)*upper+x+(sigma+y-x)/2)
    return upper


def cross_checks():
    """Independent full double sum for both ways to assign the origin ranges."""
    for translated, disjoint in product((False, True), repeat=2):
        for bits in (9, 10, 11, 17):
            choices = 2**bits
            assert 22+bits+(4 if disjoint else 1) < 50
            widths = WIDTHS[:10]
            rows = [moments(bits, b, translated) for b in widths]
            bound = -LOSS-sum(widths)*EXTRA/L
            for i, (x, y, odd, sigma) in enumerate(rows):
                after = range(i+1, len(rows))
                tail = prod(1-rows[j][0] for j in after)
                center = 1-prod(1-row[0] for row in rows[:i])
                variance = 0
                for j, k in product(after, repeat=2):
                    count = widths[j]*widths[k]
                    common = min(widths[j], widths[k])
                    identical = F(common, choices) if j == k or not disjoint else 0
                    upper = identical*V/L
                    if translated:
                        upper += (common-identical)*TWIN+(count-common)*PAIR/L**2
                    else:
                        upper += (count-identical)*CROSS
                    first, second = rows[j][0], rows[k][0]
                    variance += (upper-first*second)/((1-first)*(1-second))
                bound += tail*(odd-center*(y-x)-(x/2+sigma)*up_root(variance))
            assert bound == nested(bits, translated, 10, disjoint)
            ceiling = shorter(bits, translated)
            if bits >= 10:
                assert ceiling < F(".5")
            if disjoint:
                print("disjoint origins, translated, bits, floor and 22 upper",
                      translated, bits, float(bound), float(ceiling))


def physical():
    large_sieve()
    assert EXTRA < F("8.4e-9")
    for bits in range(10, 27):
        exponent = 23+bits
        assert exponent < 50
        # W J = K. The second progression has <2K endpoint pairs.
        assert 2*F(2**29, 2**(400-exponent)) < F(1, 2**315)
        assert F(1, 2**315) < (U/L)**2*F(1, 2**180)
        # A/X < 2^-26, R*s/X >= (255/256)2^-23 - R*m/X.
        assert F(1, 2**26) < F(255, 256*2**23)-F(1, 2**400)
        assert F(1, 2**26)+F(255, 256)+F(1, 2**56) < F(511, 512)
    for translated in (False, True):
        print("origins", "anchor step" if translated else "stride")
        for bits in range(10, 27):
            rows = certificate(bits, translated)
            first = next((h for h, row in enumerate(rows, 1) if row[-1] > F(".5")), None)
            best = max(range(23), key=lambda j: rows[j][-1])
            if bits in (10, 11, 12, 13, 17, 22, 26):
                print("bits, h=10 simple, envelope, covariance, combined, first h, best h and net",
                      bits, *(round(float(v), 12) for v in rows[9]), first, best+1,
                      round(float(rows[best][-1]), 12))
            if bits == 17:
                for h in (5, 6, 8, 10, 16, 23):
                    print("h, charged positions, inputs, net", h, sum(WIDTHS[:h]),
                          (2*K_BITS-(32 if translated else 23+bits)+h*bits+7)//8,
                          float(rows[h-1][-1]))
                assert rows[9][-1] > F(".51")
            if bits == 11 and not translated:
                assert rows[9][2] > F(".50008")
            if bits in (10, 11, 12, 17, 26):
                totals = [nested(bits, translated, h) for h in (6, 8, 10, 16, 23)]
                print("nested 6, 8, 10, 16, 23", bits, *(float(v) for v in totals))
                if bits == 11:
                    assert totals[2] > F(".502")


def budget():
    prefix_worst = short_worst = 0
    for i, width in enumerate(WIDTHS, 1):
        depth = width.bit_length()-1
        assert i+depth == 23
        before = sum(WIDTHS[:i-1])
        prefix = before+width+sum(width-(width >> j) for j in range(1, depth+1))
        short = before+width+sum(width >> j for j in range(1, depth+1))
        assert short == 2**23-1
        prefix_worst = max(prefix, prefix_worst)
        short_worst = max(short, short_worst)
    for visits in (prefix_worst, short_worst):
        remaining = (365-75)*86400-10800-2*546_863_877*F(".0066899224")-F(visits, 1000)
        slow = remaining-80-2*761_534_917*F(".001")
        fast = remaining-16
        print("visits, seconds, hours per coefficient", visits, int(slow), int(fast),
              float(slow/82800), float(fast/82800))


def conditional():
    """Enumerate two latent populations, each supplying several nested parity arms."""
    # The four columns contain respectively 0..3 occupied positions among 4.
    templates = ((), (0,), (0, 2), (0, 1, 3))
    totals = excesses = strict = 0
    for left, right in product(range(4), repeat=2):
        population = [templates[left], templates[right]]
        rates = [F(sum(sum(i < length for i in col) % 2 for col in population), 2)
                 for length in (4, 2, 1)]
        won = 0
        hits = {r+4*i for r, col in enumerate(population) for i in col}
        for residues in product(range(2), repeat=3):
            def read(r, end):
                return sum(r+4*i in hits for i in range(end)) % 2

            pick, arm = choose(residues, 3, 4, read)
            assert pick is None or pick in hits
            won += bool(arm)
            totals += 1
        assert F(won, 8) == 1-prod(1-p for p in rates)
        for centers in product((F(1, 4), F(1, 2)), repeat=3):
            q = c = e = 0
            previous = []
            for p, x in zip(rates, centers):
                previous.append((q, c))
                q += (1-q)*p
                c += (1-c)*x
                e = (1-x)*e+max(0, p-x)
                assert max(0, q-c) <= e
                strict += max(0, q-c) < e
                excesses += 1
            means = [F(sum(sum(i < length for i in col) for col in population), 2)
                     for length in (4, 2, 1)]
            exact = grouped = 0
            for i, (prior, center) in enumerate(previous):
                alpha = prod(1-x for x in centers[i+1:])
                h = alpha*sum((means[j]-centers[j])/(1-centers[j]) for j in range(i+1, 3))
                exact += alpha*prior*(means[i]-centers[i])
                grouped += alpha*center*(means[i]-centers[i])+(1-prior)*(rates[i]-centers[i])*h
            assert exact == grouped
    # Equally likely rows with all zero or all singleton columns.
    true = F(1, 2)
    naive = 1-F(1, 2)**3
    assert naive > true
    print("nested paths, excess checks, strict, adverse", totals, excesses, strict,
          float(true), float(naive))


def doubled():
    stats = 0
    for mask in range(1, 256):
        if mask.bit_count() % 2 == 0:
            continue
        for step in (7, 13):
            for anchor in (1, step-1):
                actual = {anchor+i*step for i in range(8) if (mask >> i) & 1}
                lo, gap, size = anchor, step, 8
                consumed = size
                while size > 1:
                    size //= 2
                    odd = sum(lo+2*i*gap in actual for i in range(size)) % 2
                    if not odd:
                        lo += gap
                    gap *= 2
                    consumed += size
                    assert 0 < lo < gap
                    assert sum(lo+i*gap in actual for i in range(size)) % 2
                assert lo in actual and consumed == 15
                stats += 1
    print("odd stride-doubling paths", stats)


if __name__ == "__main__":
    physical()
    cross_checks()
    budget()
    conditional()
    doubled()
