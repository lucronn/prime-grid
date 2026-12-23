"""Character collisions, a full-size modular decoding check and exact search costs."""

from fractions import Fraction
from itertools import combinations
from math import comb, exp, isqrt, log1p, prod
from time import perf_counter

from divisor_product import (combine, decode, fields, observation, project, stream,
                             unique_match)
from inverse_block import certify, fibonacci_replay
from primitive import divisors
from probe import YEAR
from word_sigma import (BLOCK, C, J, K_BITS, MIN_BLOCK_BITS, PROOF, Q, RATE, S,
                        TAKE, UPPER, constants, errors)


def alias_bound(primes):
    size = Q*prod(primes)
    assert size.bit_length()+128 < MIN_BLOCK_BITS
    bad_unit = sum(Fraction(BLOCK, p) for p in (Q, *primes))
    comparisons = comb(BLOCK, 2)+comb(comb(BLOCK, 2), 2)
    single = [Fraction(1, Q)+Fraction(3, isqrt(p)) for p in primes]
    collisions = comparisons*prod(single)
    loss = collisions+bad_unit+Fraction(1, 2**128)
    assert loss < Fraction(2, 10**9)
    print("tag comparisons, alias, nonunit, combined", comparisons, float(collisions),
          float(bad_unit), float(loss))
    return loss


def one_or_two(size=TAKE, *, max_size=None, upper=UPPER, offset_bits=0):
    """Bonferroni lower bounds for support sizes one and two, combined by order."""
    if max_size is None:
        max_size = size
    assert size <= max_size
    lower = 0
    for j in range(1, 21):
        coefficient = (-1)**(j-1)*j
        if j <= 19:
            coefficient += (-1)**j*comb(j, 2)
        if coefficient > 0:
            loss = Fraction(j*j, 2*(BLOCK-j)) if j > 1 else 0
            lower += coefficient*comb(size, j)*RATE**j*(1-loss)
        else:
            # Exp(x) <= 1/(1-x) bounds collisions of distinct CRT offsets.
            collision = Fraction(comb(j, 2)*offset_bits, 25*(BLOCK-j))
            assert 0 <= collision < 1
            lower += coefficient*comb(max_size, j)*upper**j/(1-collision)
    return lower


def price(primes):
    losses = sum(errors())+alias_bound(primes)+Fraction(1, 2**128)
    conditional = one_or_two()
    assert conditional-losses > Fraction(1, 2)
    print("modeled one or two, after losses", float(conditional), float(conditional-losses))
    for width in (0, .25, .5, 1):
        chance = 0
        for sign in (1, -1):
            p = float(RATE)*(1+sign*width)
            chance += sum(comb(TAKE, t)*p**t*exp((TAKE-t)*log1p(-p)) for t in (1, 2))/2
        print("mixture width, through two less losses", width, chance-float(losses))
    for ratio in (1, 2, 3):
        room = (YEAR-76)*86400-Fraction(BLOCK, 1000)-2*ratio*PROOF
        print("cost ratio, days/product, seconds/position, days/bisection query",
              ratio, float(room/86400), float(room/TAKE), float(room/(24*86400)))
    # Naive binary powers for key construction, with one inverse mod Q per position.
    bits = [p.bit_length() for p in primes]
    record = sum((b+7)//8 for b in bits)+4
    print("Q³P1P2 bits, projected + sum bits, key record, one packed list, tag multiplies",
          (Q**3*prod(primes)).bit_length(), (Q**3).bit_length()+sum(bits)+(Q*Q).bit_length(),
          record, TAKE*record, TAKE*sum(2*b for b in bits))


def short_characters():
    tests = 0
    largest = 0
    for q in (11, 23, 47):
        for p in fields(q):
            # Count over all translates. Values with any zero factor are ineligible.
            exponents = [((p-1)//q)*pow(a, -1, q) for a in range(1, 5)]
            counts = [0]*21
            for offset in range(1, p-3):
                tags = [pow(offset+j, exponent, p) for j, exponent in enumerate(exponents)]
                pairs = [x*y % p for x, y in combinations(tags, 2)]
                for i, (u, v) in enumerate((*combinations(tags, 2), *combinations(pairs, 2))):
                    counts[i] += u == v
            assert all(count <= Fraction(p, q)+3*(isqrt(p)+1) for count in counts)
            tests += len(counts)
            largest = max(largest, max(counts)/p)
    print("complete character comparisons, max fraction", tests, largest)


def failures():
    # Counterexamples deliberately selected after the main toy controls.
    for n in (85_007, 82_756_607):
        q = 11
        primes = fields(q)
        assert sum(divisors(n)) % q and len(divisors(n)) > 2
        assert decode([n], stream([n], q, primes), q, primes) == (0,)
    assert not certify(n) and not fibonacci_replay(n)
    print("no-hit false proposals, last in proof envelope", 85_007, n)
    primes = fields(11)
    duplicate = [(1, 1)]*3
    assert unique_match(duplicate, 1, (1, 1), primes) == ()
    assert unique_match(duplicate, 2, (1, 1), primes) == ()
    # Two copies of a key make exactly one pair when there are only two slots.
    assert unique_match(duplicate[:2], 2, (1, 1), primes) == (0, 1)


def target_rows(primes):
    # Congruences preserve all bases and exponents in the analytic prime-row formula.
    modulus = Q**3*prod(primes)
    period = modulus*(Q-1)*prod((p-1)//Q**2 for p in primes)
    assert all(period % (p-1) == 0 for p in primes)
    h = Q*pow(2, S, period*J)
    first = pow(2, K_BITS, period*J)
    first += ((C+1)*pow(h, -1, J)-first) % J
    indices = [*range(512), BLOCK-2, BLOCK-1]
    values = [(h*(first+J*(BLOCK*73+j))-1) % period for j in indices]
    assert all(n % Q == Q-1 and (n+1) % Q**2 for n in values)
    assert all(n % p for p in primes for n in values)
    # U(p^e) = p^(sum j p^j). Reduce one exponent instead of powering per divisor.
    sigma = exponent = 0
    d = 1
    for j in range(12_346):
        sigma = (sigma+d) % period
        exponent = (exponent+j*d) % period
        d = d*43 % period
    u = pow(43, exponent, modulus)
    assert sigma % Q
    tests = [(), (0,), (513,), (0, 1), (0, 513), (256, 512), (512, 513), (0, 1, 2)]
    elapsed = 0
    for hits in tests:
        rows = [(sigma, u)]+[(values[j]+1, pow(values[j], values[j], modulus)) for j in hits]
        _, value = combine(rows, modulus)
        weights = project(value, Q, primes)
        start = perf_counter()
        result = decode(values, weights, Q, primes)
        elapsed += perf_counter()-start
        if 1 <= len(hits) <= 2:
            assert result == hits
        elif len(hits) > 2:
            assert observation(weights, Q, primes) is None
        else:
            assert not result
    print("synthetic slots, supports, decoding ms", len(values), len(tests), elapsed*1000)


if __name__ == "__main__":
    constants()
    primes = fields(Q)
    print("auxiliary moduli", primes)
    price(primes)
    short_characters()
    failures()
    target_rows(primes)
