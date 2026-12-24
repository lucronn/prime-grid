"""Audit a full padded discovery exponent, the grouped check and each proof side."""

from math import gcd, lcm, prod, sqrt
from random import Random

import gmpy2 as mp
from flint import fmpz

from gfn_discovery_lift_blocks import SEED, shared, weights
from gfn_discovery_quarter_mask import first
from gfn_discovery_lift_blocks_price import (
    BITS, FOLDED, JOBS, LIMIT, SPAN, REPLAY_NS, SECOND, saving, winners,
)
from gfn_discovery_parity_grid import N
from gfn_discovery_parity_price import grid


P = (1 << 64)-59
Q = 5_594_472_617_641
MODULUS = 23*P
PERIOD = lcm(P-1, 22)
MIXED = 328_310_587


def crt(a, b):
    value = a+P*((b-a)*pow(P, -1, 23) % 23)
    assert value % P == a and value % 23 == b
    return value


def reduced(base, divisor):
    """Compute the exponent modulo the small control period before any splitting."""
    e, rem = divmod(pow(base, N, PERIOD*divisor), divisor)
    assert rem == 0
    return pow(3, e, MODULUS)


def trace(spec, plan, w, z):
    odd_divisor = w*(z >> BITS)
    exponent, remainder = divmod(mp.mpz(plan.radix//4)**N, odd_divisor)
    assert remainder == 0 and exponent.bit_length() == MIXED+1-184
    states = [1]
    words = []
    partial = 0
    offset = MIXED
    for _ in range(spec.spans):
        for width in [spec.first]+[spec.width]*spec.inside:
            offset -= width
            word = exponent[offset:offset+width]
            words.append(word)
            partial = (pow(2, width, PERIOD)*partial+int(word % PERIOD)) % PERIOD
            states.append(pow(3, partial, MODULUS))
    assert offset == MIXED-spec.spans*SPAN
    assert states[-1] == pow(3, int((exponent >> offset) % PERIOD), MODULUS)
    tail = int(exponent[:offset] % PERIOD)
    remaining = 2*N-1-BITS

    def finish(endpoint):
        x = pow(endpoint, pow(2, offset, PERIOD), MODULUS)
        x = x*pow(3, tail, MODULUS) % MODULUS
        return pow(x, pow(2, remaining, PERIOD), MODULUS)

    assert finish(states[-1]) == reduced(plan.radix, 2*w*z)
    return states, words, finish


def damage(states, draws, width, element, order):
    """Choose two coordinated errors after revealing the tape, for a negative control."""
    a, b = draws[-1][-2:]
    assert pow(element, order, MODULUS) == 1 and element != 1
    first_error = pow(element, b, MODULUS)
    second_error = pow(element, -a, MODULUS)
    assert pow(first_error, a, MODULUS)*pow(second_error, b, MODULUS) % MODULUS == 1
    ratio = pow(first_error, pow(2, width, order), MODULUS)*second_error % MODULUS
    assert ratio != 1
    altered = states.copy()
    altered[-2] = altered[-2]*first_error % MODULUS
    altered[-1] = altered[-1]*ratio % MODULUS
    assert gcd(altered[-1], MODULUS) == 1
    return altered


def recount(bill):
    """Count run construction from binary digits and the saturated correction."""
    spec = bill.spec
    height = 41
    widths = [spec.first]+[spec.width]*spec.inside
    assert spec.colors == 6 and spec.height == height and len(widths) == 11
    bins = sum(1 for j in range(-1, 15) for color in range(6) if color or j % 2 == 0)
    assert bill.images == bins+15+12
    # Including all H-bit weights, this saturates the scan's bit-length cap.
    limit = sum((1 << b)-1 for b in widths)*spec.spans << height
    # The price charges even the leading bit as a square.
    squares = limit.bit_length()
    products = 6
    for length in (spec.first-height, spec.width-spec.first):
        start = int(sqrt(length*11_020_750/6_885_231))
        costs = []
        for run in range(start-16, start+17):
            binary = bin(run)[3:]
            build = sum(1+int(b) for b in binary)
            packets, singles = divmod(length, run)
            mult = build+packets+singles
            costs.append((mult*11_020_750+(run-1)*6_885_231, run-1, mult))
        _, extra, mult = min(costs)
        squares += extra
        products += mult
    for _ in range(spec.spans):
        squares += 2*(height-1)
        products += 2*height+1+16*spec.inside
    for terms, bits in ((bins, 37), (bins+1, height)):
        squares += bits
        products += sum(terms+30 for _ in range(0, bits, 4))
    squares += height
    products += 6+height+1
    assert (bill.squares, bill.products) == (squares, products)
    assert bill.overhead == (3278+1)*(11_020_750+1_734_849+2_342_257)+2_342_257+308*SECOND
    print("Recounted squares, products, images", squares, products, bill.images)


def audit():
    assert fmpz(P).is_prime() and fmpz(Q).is_prime() and Q > LIMIT and (P-1) % Q == 0
    bill = winners(298)["colors"]
    spec = bill.spec
    assert (spec.width, spec.first, spec.inside) == (96_624, 82_336, 10)
    assert spec.samples == 3278 and spec.spans*SPAN == 312_475_648
    plan = first()
    sides = [q**2 for q, *_ in plan.fields[:5]]+[11**11]
    w = prod(sides)
    z = (plan.s*11**10) << BITS
    states, words, finish = trace(spec, plan, w, z)
    draws = weights(spec, Random(SEED+2))
    expected = reduced(plan.radix, 2*w)
    low = crt(1, 9)
    high = crt(pow(2, (P-1)//Q, P), 1)
    assert gcd(Q, z) == 1 and z % 11 == 0
    for label, order, generator in (("clean", 1, 1), ("small", 11, low), ("large", Q, high)):
        trial = states if order == 1 else damage(states, draws, spec.width, generator, order)
        left, right, used = shared(spec, trial, words, MODULUS, draws)
        assert left == right and all(trial)
        before = finish(trial[-1])
        assert (before == finish(states[-1])) == (order == 1)
        restored = pow(before, z, MODULUS)
        assert (restored == expected) == (order <= LIMIT)
        sign, branches, _ = grid.carry.side_tree(restored, MODULUS, sides)
        actual = [sign, *branches]
        targets = [reduced(plan.radix, 2*d) for d in [1, *sorted(sides, reverse=True)]]
        matched = sum(x == y for x, y in zip(actual, targets, strict=True))
        assert matched == (len(targets) if order <= LIMIT else 0)
        print("Group", label, trial[-1], before, restored, matched, used.squares, used.products)
        if order > LIMIT:
            fresh = weights(spec, Random(SEED+3))
            left, right, _ = shared(spec, trial, words, MODULUS, fresh)
            assert left != right
    # Independent full-price reconstruction and integer first-denial check.
    recount(bill)
    _, groups, spare = saving(bill, FOLDED)
    assert groups == 1 and 1818*REPLAY_NS <= spare*JOBS < 1819*REPLAY_NS
    print("Widths, steps, checks, replay slots", spec.first, spec.width,
          spec.spans*SPAN, spec.samples, int(spare*JOBS//REPLAY_NS))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    audit()
