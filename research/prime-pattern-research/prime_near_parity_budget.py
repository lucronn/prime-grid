"""Annual parity budgets on wrapped, screened near-square labels."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from functools import cache
from math import ceil, comb

from prime_near_affine_trials import DENSITY
from prime_near_depth import supply, test_seconds
from theta_decode import Field


REPLIES = 19
TRIES = 7
CAP = TRIES << REPLIES
ANNUAL = (365-75)*86400
RISK = D(".002002")
TF43_COUNT = ceil(supply(43)[3])
SURVIVAL = D("2.999")/43+D("3e-18")
WORD = 2**64


def optimal(n, p, questions, tries):
    """Exact decision recursion on the current set of possible flag vectors."""
    states = range(1 << n)
    weights = [p.numerator**s.bit_count()*(p.denominator-p.numerator)**(n-s.bit_count())
               for s in states]
    outcomes = [sum(1 << s for s in states if (s & mask).bit_count() % 2) for mask in states]

    @cache
    def mass(possible):
        return sum(w for i, w in enumerate(weights) if possible >> i & 1)

    @cache
    def best(possible, q, m):
        if not m or not possible:
            return 0
        value = 0
        for i in range(n):
            hit = possible & outcomes[1 << i]
            value = max(value, mass(hit)+best(possible ^ hit, q, m-1))
        if q:
            for event in outcomes:
                odd = possible & event
                if odd and odd != possible:
                    value = max(value, best(odd, q-1, m)+best(possible ^ odd, q-1, m))
        return value

    return F(best((1 << (1 << n))-1, questions, tries), p.denominator**n)


def parity_bound(p, questions, tries):
    miss = (1-p)**tries
    for j in range(questions):
        miss *= (1+(1-2*p)**(tries << j))/2
    return 1-miss


def decisions():
    count = 0
    for n in (4, 5):
        for p in (F(1, 5), F(1, 3), F(1, 2)):
            for q, m in ((2, 1), (1, 2), (1, 1), (0, 3)):
                assert optimal(n, p, q, m) == parity_bound(p, q, m)
                count += 1
    # Four equally likely singleton states and one empty state.
    assert F(4, 5) > parity_bound(F(1, 5), 2, 1)
    print("optimal trees", count, "dependent singleton", .8, "iid", parity_bound(F(1, 5), 2, 1))


def descend(mask, size, m):
    while size > m:
        size //= 2
        left = mask & ((1 << size)-1)
        mask = left if left.bit_count() % 2 else mask >> size
    return bool(mask)


def permutation_tests():
    totals = Counter()
    for q, m in ((1, 2), (2, 2), (2, 3), (3, 1), (3, 2), (4, 1)):
        size = m << q
        missed = Counter(mask.bit_count() for mask in range(1 << size) if not descend(mask, size, m))
        assert not descend(3, size, m)
        for t in range(size+1):
            if t % 2:
                assert missed[t] == 0
            assert missed[t]*(t+1)*size <= (size-t)*comb(size, t)
            numerator = 2*comb(size, t+1) if t % 2 == 0 else 0
            coefficient = sum(2*comb(m, j)*missed[t+1-j] for j in range(1, m+1, 2))
            assert numerator == coefficient*2**q
            totals["coefficients"] += 1
        totals["subsets"] += 1 << size
        totals["nonempty misses"] += sum(missed.values())-1
    print("permutation", dict(totals))


def orientations():
    field = Field(4)
    assert Field(22).modulus == 2**22+3
    hist = Counter()
    for beta in range(16):
        for alpha in range(16):
            word = 0
            x = alpha
            for i in range(8):
                word |= (x & 1) << i
                x = field.mul(beta, x)
            for c in range(8):
                affine = sum(((i & c).bit_count() % 2) << i for i in range(8))
                hist[word ^ affine] += 1
                hist[word ^ affine ^ 255] += 1
    checks = 0
    for pairs in range(2, 9):
        for mask in range(1, 1 << pairs):
            if mask.bit_count() % 2:
                continue
            projected = Counter()
            for word, count in hist.items():
                projected[word & mask] += count
            parity = Counter()
            for pattern, count in projected.items():
                parity[pattern.bit_count() % 2] += count
            # All shifts of the projected bits represent all choices of marked endpoints.
            assert min(parity[0], parity[1]) >= 2*max(projected.values())
            checks += 1 << mask.bit_count()
    assert all(sum((i & c).bit_count() for i in range(4)) % 2 == 0 for c in range(8))
    print("paired orientations", checks, "shifted cases", len(hist), "distinct masks")


def moment_checks():
    for count in range(33):
        for j in range(-32, 33):
            u = F(j, 32)
            value = u**count
            lower = 1-count*(1-u)
            assert lower <= value <= lower+comb(count, 2)*(1-u)**2
    print("integer moment checks", 33*65)


def occupancy(n):
    # Integrate (1-zv+z²v²/2)^4 on v in [0,2] with normalized measure.
    z = n*F(DENSITY)
    assert 0 < z < F(1, 2)
    polynomial = [F(1)]
    for _ in range(4):
        updated = [F(0)]*(len(polynomial)+2)
        for i, coeff in enumerate(polynomial):
            updated[i] += coeff
            updated[i+1] -= z*coeff
            updated[i+2] += z*z*coeff/2
        polynomial = updated
    miss = sum(coeff*2**j/(j+1) for j, coeff in enumerate(polynomial))
    samples = 10000
    approximate = 0
    for i in range(samples):
        x = float(z)*(2*i+1)/samples
        approximate += (1-x+x*x/2)**4/samples
    assert abs(float(miss)-approximate) < 1e-8
    positive = 1-(1-z+z*z/2)**4
    odd = (1-(1-2*z+2*z*z)**4)/2
    paired = (2*positive+odd)/3
    large = F(2, 3)*(1-F(2, 3)**4)
    assert paired < 1-miss < large
    return tuple(D(x.numerator)/x.denominator for x in (1-miss, paired))


def seconds(n, power):
    proposals = ceil((3*n+F(2*TF43_COUNT*n*n, WORD))*2**power)
    cost = D(1060)+D(".0010003")*n+D("5e-9")*2**43
    cost += D("6e-6")*TF43_COUNT+D(".25e-6")*proposals
    return cost, proposals


def proof_time(ms, m):
    primary, replay = test_seconds(D(ms)/1000)
    return m*(primary+2)+replay+2


def clocks():
    for bits in (47, 48):
        relative = D(bits)*D(2).ln()
        active_lower = D(2)**bits/(2*relative)*(1+1/relative+2/relative**2+6/relative**3-D(".01"))
        lower = D("6e-6")*active_lower+D("5e-9")*2**bits
        rate = DENSITY*(1+D("1e-12"))/(D("2.995")/bits-D("3e-18"))
        any_binary = 1-(1-rate)**(10*2**18)
        parity = parity_bound(rate, 19, 6)
        print("hidden TF", bits, "seconds", float(lower), "arbitrary", float(any_binary),
              "parity six", float(parity))
        assert any_binary < D(".491")
        if bits == 47:
            assert parity < D(".499") and lower+proof_time(0, 6) > ANNUAL
        else:
            assert lower > ANNUAL
    for ms, cap in ((0, 10), (1, 8)):
        assert proof_time(ms, cap) < ANNUAL < proof_time(ms, cap+1)
    for n in (12_900_000, 13_000_000, 13_050_000):
        mean = 4*n*SURVIVAL
        assert mean < CAP
        overflow = mean/(mean+(CAP-mean)**2)
        shuffled, paired = occupancy(n)
        for power in (12, 16):
            per_block, visits = seconds(n, power)
            loss = overflow+RISK+4*D(2)**-power+D(2)**-70
            f, g = shuffled-loss, paired-loss
            print("parity", n, power, "gross", float(shuffled), float(paired),
                  "overflow", float(overflow), "net", float(f), float(g))
            if n != 13_000_000:
                continue
            # Charge the whole permutation and two complete scans even on the paired route.
            randomness = 4*510+16*CAP+ceil(66*REPLIES/8)
            fixed = 4*per_block+80*ceil(randomness/41524201)+D(".003")*CAP
            print("per-block dispatch cap", visits, "CPU seconds", float(fixed))
            for ms in (0, 1):
                left = ANNUAL-fixed-proof_time(ms, TRIES)
                print("annual parity", power, ms, float(left), "per reply", float(left/REPLIES))
                if power == 12:
                    assert g-REPLIES*D(".00019") > D(".50") and left > 0
                elif ms == 1:
                    assert left < 0


def volume(d, lies):
    return sum(comb(d, j) for j in range(lies+1))


def prefixes():
    n, m, blocks = 15_000_000, 2**20, 3
    z = DENSITY*n
    mu = SURVIVAL*n
    assert mu < m
    cap_debit = ((mu+(m-mu)**2).sqrt()-(m-mu))/(2*m)
    price, _ = seconds(n, 12)
    price += 80*ceil((510+16*n)/41524201)
    clean = z-z*z/2-cap_debit-D(2)**-12-D(2)**-70
    net = 1-(1-clean)**blocks-RISK
    for d, errors in ((19, 0), (24, 1), (28, 2), (32, 3)):
        weight = blocks*m*volume(d, errors)
        assert blocks*m*volume(d-1, errors) > 6*2**(d-1)
        for r in range(d, 0, -1):
            jump = max(comb(r-1, j) for j in range(errors+1))
            weight = (weight+jump)//2
        assert weight <= 6
        print("OR prefix", d, errors, "list", weight, "net", float(net))
        for ms in (0, 1):
            # Extra full position visits and two hours for weight tracking.
            left = ANNUAL-blocks*price-proof_time(ms, 6)-D(".003")*blocks*m-7200
            print("OR seconds per reply", ms, float(left/d))
            assert left > 0
    assert net > D(".508")


if __name__ == "__main__":
    decisions()
    permutation_tests()
    orientations()
    moment_checks()
    clocks()
    prefixes()
