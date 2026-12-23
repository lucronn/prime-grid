"""Exact controls and information limits for fresh cubic sign observations."""

from collections import Counter
from decimal import localcontext
from math import comb

from flint import arb, ctx
from gmpy2 import jacobi

from gfn_pooled_bits import YEAR
from gfn_single_tag import HEIGHT, INVENTORY, LOSS, TARGET, nominal, proof_prices
from gfn_size_conditioning import HEIGHTS
from structure import primes_through


ZERO = 256
CALLS = 37_812_943
HISTORICAL = "112353.622917"
RESERVES = ("1953.681937", "119.125625")


def distribution(modulus, root):
    """Enumerate the entire tape alphabet, including the exceptional event."""
    assert pow(root, 4, modulus) == modulus-1
    units = [pow(root, i, modulus) for i in range(8)]
    result = Counter()
    for x in range(modulus):
        y = pow(x, 3, modulus)
        word = 0
        for i, u in enumerate(units):
            symbol = jacobi(y*y+y*u+u*u, modulus)
            if not symbol:
                word = ZERO
                break
            if symbol < 0:
                word |= 1 << i
        result[word] += 1
    return result


def eighth_root(modulus):
    return next(u for u in range(2, modulus) if pow(u, 4, modulus) == modulus-1)


def check_walsh(counts, inert):
    """Check every nonconstant coefficient by integer comparisons."""
    clean = sum(counts.values())-counts[ZERO]
    for mask in range(1, 256):
        coefficient = sum((-1)**((w & mask).bit_count())*n
                          for w, n in counts.items() if w != ZERO)
        degree = 2*mask.bit_count()
        excess = max(0, abs(coefficient)*inert-clean)
        assert excess**2 <= (degree-2)**2*inert*clean**2
        if degree == 2 and clean == inert:
            assert coefficient == -1


def controls():
    fields = checks = zeros = points = 0
    for prime in primes_through(521):
        if prime % 8 != 1:
            continue
        counts = distribution(prime, eighth_root(prime))
        assert counts[ZERO] == (48 if prime % 9 == 1 else 0)
        if prime % 3 == 2:
            check_walsh(counts, prime)
            checks += 255
        fields += 1
        zeros += counts[ZERO]
        points += prime
    print("Fields, inputs, zeros, Walsh checks", fields, points, zeros, checks)
    assert zeros > 0 and checks > 0

    cases = [((17, 3),), ((17, 1), (73, 1)), ((41, 1), (17, 2)),
             ((17, 1), (73, 2)), ((17, 1), (97, 1)), ((41, 1), (89, 1), (17, 1))]
    points = zeros = 0
    for factors in cases:
        modulus = 1
        for prime, power in factors:
            modulus *= prime**power
        assert modulus % 3 == 2
        root = eighth_root(modulus)
        direct = distribution(modulus, root)
        folded = Counter({0: 1})
        for prime, power in factors:
            component = distribution(prime, root % prime)
            combined = Counter()
            for left, n in folded.items():
                for right, m in component.items():
                    if ZERO in (left, right):
                        key = ZERO
                    else:
                        key = left ^ (right if power % 2 else 0)
                    combined[key] += n*m*prime**(power-1)
            folded = combined
        assert direct == folded
        for prime, power in factors:
            if prime % 3 == 2 and power % 2:
                check_walsh(direct, prime)
        zeros += direct[ZERO]
        points += modulus
    print("CRT panels, inputs, zeros", len(cases), points, zeros)


def character_limits(bits):
    lower = arb(2)**bits
    biases = [(2*j-2)/lower.sqrt()+1/lower for j in range(1, 9)]
    deviation = sum(comb(8, j)*v for j, v in enumerate(biases, 1))
    square = sum(comb(8, j)*v*v for j, v in enumerate(biases, 1))
    return deviation, square


def zero_limit(bits):
    """Union bound over possible distinct divisor positions, with a BT cap at 44."""
    positions = HEIGHT//bits
    lower = arb(2)**bits
    simple = 48*positions/lower
    if bits == 79:
        return simple
    assert bits == 44
    modulus = 9 << 24
    split = arb(2)**24
    bound = 48*(6*(split.log()/(lower/modulus).log()).log()+positions/split)/modulus
    assert lower > modulus and lower < split*modulus and bound < simple
    return bound


def ceiling(calls, marginal, zero, divergence, slots=1):
    """Upper bound on the probability of a prime among the paid finalists."""
    discarded = slots+zero*calls
    information = divergence*calls
    log_miss = discarded*(1-marginal).log()-marginal*(
        information+(2*discarded*information).sqrt())
    return 1-log_miss.exp()


def crossing(target, marginal, zero, divergence):
    def score(calls):
        return ceiling(calls, marginal, zero, divergence)

    low, high = 0, 1
    while score(high) < target:
        high *= 2
    while high-low > 1:
        mid = (low+high)//2
        value = score(mid)
        if value < target:
            low = mid
        else:
            assert value > target
            high = mid
    assert score(high-1) < target < score(high)
    return high


def study():
    target = arb(str(TARGET))
    proof = arb(str(list(proof_prices())[-1][2]))
    reserve = sum(arb(v) for v in RESERVES)*YEAR+proof
    budgets = [arb(HISTORICAL)*YEAR/share-reserve for share in (1, 2, 10)]
    one_read = arb((HEIGHTS[0]+7)//8)/320_000_000_000
    prime_deviation, _ = character_limits(1024)
    prime_allowance = arb("1e-100")
    assert 2*prime_deviation < prime_allowance
    for bits in (44, 79):
        delta, square = character_limits(bits)
        assert delta < 1
        divergence = square/(2*(1-delta))+prime_allowance
        zero = zero_limit(bits)
        print("Depth, D, A, KL, zero", bits,
              *(v.str(17) for v in (delta, square, divergence, zero)))
        for density, net in ((100, ".500088250030704"), (99, ".500088407581535")):
            p = nominal(HEIGHT, bits)*density/100
            rows = int(((1-target).log()/(1-p).log()).ceil().unique_fmpz())
            assert 1-(1-p)**(rows-1) < target < 1-(1-p)**rows
            if bits == 44:
                assert rows <= INVENTORY
            limit = ceiling(CALLS, p, zero, divergence)
            calls = crossing(target, p, zero, divergence)
            matched = crossing(arb(net)+arb(str(LOSS)), p, zero, divergence)
            print("Density %, p, minimum supply, ceiling, necessary calls, net-matched calls",
                  density, p.str(16), rows, limit.str(16), calls, matched)
            print("Net-matched seconds per observation at full/half/tenth with reserves",
                  *((money/matched).str(14) for money in budgets))
            print("Net-matched one full read per observation at 320 GB/s, T4-years",
                  (one_read*matched/YEAR).str(15))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        controls()
        study()
