"""Convex harmonic loss in the mixed sieve for one signed address digit."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import accumulate, product
from math import factorial, log, prod

from gfn_theta_line_circle_cofactor import LOG_LOW, N, Y, up
from gfn_theta_line_circle_local import RISK, SIGNS, score, signed_product
from gfn_theta_line_circle_project import B
from gfn_theta_line_linear import FLOOR
from structure import primes_through


def weighted_ceiling():
    assert signed_product() <= 49
    saving = (1 - F(25, B) - 64/(B*LOG_LOW))/4
    assert 0 < saving < F(1, 4)
    # A partial sum at a positive exponent is a lower bound on exp(saving).
    lower = sum(saving**j/factorial(j) for j in range(7))
    value = up(49/lower)
    assert value < F("38.162")
    return value


def prices():
    ceiling = weighted_ceiling()
    print("Discounted factor ceiling", float(ceiling))
    assert N == 2**23 and Y == 2**25
    for slots, factor in ((512, 49), (512, ceiling), (1024, ceiling)):
        error = up(RISK*(slots-1)*factor)
        floors = [score(error, rho) for rho in (D(1), D(".99"))]
        print("Slots, bound, loss, floors", slots, float(factor), float(error),
              *(round(x, 12) for x in floors))
        assert (min(floors) > FLOOR) == (slots == 512 and factor == ceiling)


def mass(primes, limit):
    """Harmonic masses in each integer degree, including every prime power."""
    values = [F(1)]+[F(0)]*limit
    for p in primes:
        degree = p.bit_length()-1
        for j in range(degree, limit+1):
            values[j] += values[j-degree]/p
    return values


def denominator(primes, allowed, limit):
    """Sum over squarefree radicals weighted by forbidden residue counts."""
    total = F(0)
    for selection in product((False, True), repeat=len(primes)):
        support = [p for p, keep in zip(primes, selection) if keep]
        if sum(p.bit_length()-1 for p in support) <= limit:
            ranks = [1 if p in allowed else 2 for p in support]
            total += prod(F(t, p-t) for t, p in zip(ranks, support))
    return total


def toys():
    primes = (5, 7, 11, 13, 17)
    checked = strict = chords = 0
    for limit in (5, 9, 13):
        all_mass = mass(primes, limit)
        cumulative = list(accumulate(all_mass))
        slope = min(cumulative[t-1]/t for t in range(1, limit+1))
        area = sum(cumulative[:-1])
        for mask in product((False, True), repeat=len(primes)):
            allowed = [p for p, keep in zip(primes, mask) if keep]
            forbidden = [p for p in primes if p not in allowed]
            free = mass(allowed, limit)
            banned = mass(forbidden, limit)
            integral = [F(0)]+list(accumulate(accumulate(banned[:-1])))
            pairs = sum(h*cumulative[limit-j] for j, h in enumerate(banned))
            assert denominator(primes, allowed, limit) >= pairs >= slope*integral[-1]
            assert area == sum(c*integral[limit-j] for j, c in enumerate(free))
            assert area >= slope*limit**2/2
            for j in range(limit+1):
                assert limit*integral[limit-j] <= (limit-j)*integral[-1]
                chords += 1
            discounted = sum(x*F(limit-j, limit) for j, x in enumerate(free))
            euler = prod(F(p*limit, p*limit-limit+p.bit_length()-1) for p in allowed)
            full = prod(F(p, p-1) for p in allowed)
            assert area <= integral[-1]*discounted
            assert discounted <= euler <= full
            assert pairs >= (slope*limit)**2/(2*euler)
            strict += discounted < euler < full
            checked += 1
    assert strict and strict < checked
    print("Toy denominators, chord checks, strict discounts", checked, chords, strict)


def prime_checks():
    """Small numerical controls of the character projection and omitted powers."""
    checked = 0
    for power in (5, 8, 13):
        cutoff = 1 << power
        primes = primes_through(cutoff)
        for start in (2, 4, 16):
            logs = [0.0]*3
            total = target = higher = 0.0
            for p in primes:
                if p == 2:
                    continue
                q = p
                while q <= cutoff:
                    if q > start:
                        term = log(p)/q
                        total += term
                        for i, row in enumerate(SIGNS):
                            logs[i] += row[(q//2) % 4]*term
                        if q % 8 == 1:
                            if q == p:
                                target += term
                            else:
                                higher += term
                    q *= p
            assert abs((total+sum(logs))/4-target-higher) < 1e-12
            assert higher < 3 and max(map(abs, logs)) < 16
            assert total >= log(cutoff/start)-4
            assert target >= (log(cutoff/start)-64)/4
            checked += 1
    print("Prime projection comparisons", checked)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 48
        prices()
    toys()
    prime_checks()
