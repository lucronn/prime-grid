"""Measure class-one exclusions when restricting a quartic generator to powers."""
from math import gcd

from flint import arb, ctx, fmpz

from grid_strip_holdout import small_primes


N = 332_192_810
DEPTHS = (2, 3, 4, 6, 16)
FIRST = 65_536
LAST = 2_000_000


def local_roots(p, h):
    if p % 12 != 1:
        return 0
    count = gcd(1 << h, p-1)
    return count if pow(-36, (p-1)//count, p) == 1 else 0


def screens():
    two = arb(2)
    assert N * two.log() > 100_000_000 * arb(10).log()
    # Even/odd Bonferroni truncation at 44/43 for either screen.
    order = 44
    gap = (2 * arb(1).exp()/order)**order
    rounding = (order+1) * two**(37*order - 1994)
    assert LAST < 2**21 and gap + rounding < two**-132
    assert 2 * two**-132 / arb("0.12") < two**-127
    primes = [p for p in small_primes(LAST) if p % 12 == 1]
    for h in DEPTHS:
        degree = 1 << h
        r = int(((arb(N)/degree - 2000) * two.log() / arb(3).log()).ceil().unique_fmpz())
        scale = r * arb(3).log() / two.log()
        assert scale > 2001 and degree * (scale+2000) >= N
        assert (6 + degree * (scale+2001)) * two.log() < 100_052_000 * arb(10).log()
        count_one = count_five = roots_one = roots_five = 0
        total = arb(0)
        through_first = after_one = after_five = arb(1)
        for p in primes:
            count = local_roots(p, h)
            if p % 24 == 13:
                assert count == 4
            if not count:
                continue
            rate = arb(count)/p
            total += rate
            if p % 24 == 1:
                count_one += 1
                roots_one += count
                if p > FIRST:
                    after_one *= 1-rate
            else:
                count_five += 1
                roots_five += count
                if p > FIRST:
                    after_five *= 1-rate
            if p <= FIRST:
                through_first *= 1-rate
        assert total < 2 and through_first * after_one * after_five > arb("0.12")
        assert (count_five, roots_five) == (18_673, 74_692)
        print("h, r, class-one support, roots, losses by class, combined survival",
              h, r, count_one, roots_one, (1-after_one).str(14),
              (1-after_five).str(14), (through_first*after_one*after_five).str(14))


def reduced():
    # The constant cubic character at 17 in the basis (1,sqrt(-3)).
    a, b = 1, 0
    for _ in range(96):
        a, b = (-5*a - 6*b) % 17, (2*a - 5*b) % 17
    assert (a, b) == (8, 8)
    for h in DEPTHS:
        for p in small_primes(1000):
            if p <= 3:
                continue
            observed = sum((1+36*pow(x, 1 << h, p)) % p == 0 for x in range(p))
            assert observed == local_roots(p, h)
    for h in (2, 3, 4, 6):
        tested = accepted = largest = 0
        for r in range(2, 8):
            for u in range(1, 3**r, 2):
                if 3**r*u % 17 != 1:
                    continue
                scale = (3**r*u)**(1 << (h-2))
                label = 1 + 36*scale**4
                assert label < 3**(2*(r*(1 << h)+2))
                value = pow(17, (label-1)//3, label)
                proof = (4*scale*value + 2*scale + 6*scale**2 - 1) % label == 0
                if label.bit_length() < 120:
                    assert proof == bool(fmpz(label).is_prime())
                if proof:
                    assert pow(value, 3, label) == 1 and gcd(value-1, label) == 1
                    largest = max(largest, label.bit_length())
                else:
                    assert pow(2, label-1, label) != 1
                tested += 1
                accepted += proof
        print("Reduced h, tested, certified, largest prime bits", h, tested, accepted, largest)


if __name__ == "__main__":
    ctx.prec = 160
    ctx.threads = 1
    screens()
    reduced()
