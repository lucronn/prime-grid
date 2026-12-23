"""Compact binary rejection masks, early stopping, and a one-job cost threshold."""

from decimal import Decimal as D
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from random import Random

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fq_default_ctx

from gfn_late_tag import TARGET, exact_retries
from gfn_size_conditioning import INVENTORY, nominal


HEIGHT = 333_192_839
BITS = 32
LIMIT = 2*INVENTORY+20_000+BITS
LOSS = D(".0040042001")
PANEL = ((D(".006450033048"), D(".006313053088")),
         (D(".007252794350"), D(".007198244317")))


def binary_field(degree):
    z = fmpz_mod_poly_ctx(2).gen()
    modulus = z**degree+z+1
    assert modulus.is_irreducible()
    return fq_default_ctx(modulus=modulus, var="z")


def element(field, bits):
    return field([int(v) for v in reversed(bin(bits)[2:])])


def word(value):
    return sum(int(v) << i for i, v in enumerate(value.to_list()))


def reciprocal(q, x, y):
    value = x*0
    for bit in bin(q)[2:]:
        value = value*x+int(bit)
    value += y
    return value if value.is_zero() else 1/value


def mask_seed(field, rng):
    x, y = (element(field, rng.getrandbits(127)) for _ in range(2))
    return x, y, rng.getrandbits(127)


def bit_probe(support, field, rng):
    x, y, direction = mask_seed(field, rng)
    total = field.zero()
    parity = 0
    for q in support:
        term = reciprocal(q, x, y)
        total += term
        parity ^= (word(term) & direction).bit_count() % 2
    assert parity == (word(total) & direction).bit_count() % 2
    return parity


def field_checks():
    field = binary_field(4)
    points = [element(field, i) for i in range(16)]
    values = [1, 2, 4, 7, 17]
    trials = collisions = poles = 0
    for size in (1, 2, 3, 4):
        for support in combinations(values, size):
            degree = max(support).bit_length()-1
            zero = accepted = 0
            for x in points:
                packed = [sum((x**j for j in range(q.bit_length()) if (q >> j) & 1),
                              field.zero()) for q in support]
                collides = len({word(value) for value in packed}) < size
                collisions += int(collides)
                zeros = 0
                for y in points:
                    terms = [reciprocal(q, x, y) for q in support]
                    assert all(term*(value+y) == int(not (value+y).is_zero())
                               for term, value in zip(terms, packed, strict=True))
                    poles += int(y in packed)
                    total = sum(terms, field.zero())
                    zero += int(total.is_zero())
                    zeros += int(total.is_zero())
                    packed_words = [word(term) for term in terms]
                    combined = word(total)
                    for mask in range(16):
                        bit = sum((mask & v).bit_count() for v in packed_words) % 2
                        assert bit == (combined & mask).bit_count() % 2
                        accepted += 1-bit
                        trials += 1
                if not collides:
                    assert zeros <= 2*size-1
            assert zero <= 16*(comb(size, 2)*degree+2*size-1)
            assert accepted == 8*(256+zero)
    assert min(collisions, poles) > 0
    print("Small field masks, colliding x, poles", trials, collisions, poles)


def reduced_panel():
    field = binary_field(127)
    rng = Random(20261221191)
    primes = [q for q in range(33, 96**2+1, 8) if fmpz(q).is_prime()]
    positive = even = live = tags = rejected = parity_checks = complete = ordinary = 0
    bits = []
    for base in range(4, 97, 2):
        n = base**4+1
        if n % 17 == 0:
            continue
        live += 1
        panel = [q for q in primes if q <= isqrt(n)]
        complete += len(panel)
        count = 0
        for q in panel:
            count += 1
            if pow(base, 4, q) == q-1:
                break
        ordinary += count
        prime = bool(fmpz(n).is_prime())
        positive += prime
        for j in range(1, BITS+1):
            support = [q for q in panel if pow(base, 4, q) == q-1]
            assert prime == (not support)
            if j == 1:
                even += bool(support) and len(support) % 2 == 0
            parity_checks += len(panel)
            if bit_probe(support, field, rng):
                assert not prime
                rejected += 1
                break
        else:
            tags += 1
        bits.append(j)
    assert tags == positive and rejected and even
    assert ordinary < complete < parity_checks
    print("Survivors, prime, rejected, tags, even, bits", live, positive, rejected, tags, even,
          sum(bits))
    print("Modular checks early, entire, repeated", ordinary, complete, parity_checks)


def fair_checks():
    """Exact all-composite trees, including termination after the first false tag."""
    panels = 0
    for n, depth in product(range(1, 5), range(1, 5)):
        false = calls = 0
        for words in product(range(1 << depth), repeat=n):
            for value in words:
                calls += depth if not value else (value & -value).bit_length()
                if not value:
                    false += 1
                    break
        total = 1 << (n*depth)
        miss = 1-Fraction(1, 1 << depth)
        assert Fraction(false, total) == 1-miss**n
        assert Fraction(calls, total) == 2*miss*sum(miss**j for j in range(n))
        assert Fraction(calls, total) >= 2*n*miss**n
        panels += total
    print("Fair binary trees, leaf assignments", 16, panels)


def proof_prices():
    retries = exact_retries(1)
    assert retries == 8
    replay = D("2911279.907665")
    for m, t in PANEL:
        span = 1 << 23
        primary = (HEIGHT-4*span-1)*m+(4*span-1)*t+D("51851.492421711598")
        retry = 4625+D("1.05")*((1 << 20)*m+D("58.055971")+D("21.21948519")
                                 +3*D("32.161051"))
        bill = 10_800+replay+primary+retries*retry
        yield primary, retry, bill


def annual():
    assert INVENTORY == 3_271_642
    print("Cap and ratio to all bits", LIMIT, float(Fraction(BITS*INVENTORY, LIMIT)))
    for primary, retry, bill in proof_prices():
        remaining = 31_557_600-bill
        assert remaining > 3*LIMIT
        print("Primary, retry, annual base, fixed/sequential seconds per probe",
              *(round(v, 10) for v in (primary, retry, bill, remaining/(BITS*INVENTORY),
                                       remaining/LIMIT)))
    count = HEIGHT//44
    possible = comb(count, 2)*(HEIGHT//2)+2*count-1
    error = arb(possible)/2**127
    assert error < arb(2)**-54
    rate = (1+error)/2
    allowance = LIMIT-BITS
    margin = allowance*(1-rate)-INVENTORY
    tail = (-2*margin**2/allowance).exp()
    assert margin > 0 and tail < arb("5.84e-14")
    risk = INVENTORY*rate**BITS
    print("Support, bad-seed ceiling, false-tag union, cap tail",
          count, *(v.str(16) for v in (error, risk, tail)))
    for density in (arb(1), arb(99)/100):
        p = density*nominal(HEIGHT, 44)
        occupied = 1-(1-p)**INVENTORY
        net = occupied-risk-tail-arb(str(LOSS))
        required = arb(str(TARGET))+tail
        max_false = (occupied-required)/INVENTORY
        max_drop = 1-((required+risk)/occupied)**(arb(1)/BITS)
        r = 1
        while INVENTORY*rate**r > occupied-required:
            r += 1
        assert INVENTORY*rate**r < occupied-required < INVENTORY*rate**(r-1)
        assert net > arb(".50")
        print("Density, inventory, net, maximum false tag, per-bit prime drop, first depth",
              *(v.str(16) for v in (density, occupied, net, max_false, max_drop)), r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with ctx.workprec(192):
        annual()
    field_checks()
    fair_checks()
    reduced_panel()
