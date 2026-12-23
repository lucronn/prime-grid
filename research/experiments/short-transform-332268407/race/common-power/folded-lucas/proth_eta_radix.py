"""Check the dyadic weights for the clipped inverse graph, including its discarded tail."""

from bisect import bisect_right
from collections import Counter
from math import prod
from random import Random

from flint import fmpz

from proth_eta import COUNT, EXPONENT
from proth_eta_band import UPPER
from proth_eta_erasure import (BASE, FOUR_LIMIT, LIMIT, PRIME, STRIDE, forecast,
                               trial_support, update_mask, verified_tile)
from proth_eta_moments import band
from proth_eta_poles import coefficient_records


def floor_log2(numerator, denominator):
    shift = numerator.bit_length()-denominator.bit_length()
    if (numerator << max(0, -shift)) < (denominator << max(0, shift)):
        shift -= 1
    return shift


LEADERS = tuple(range(32, 64))
FOUR = (32, 38, 45, 54)


def leader_index(n, leaders):
    """Index the last leading-bit boundary at or below n."""
    i = n.bit_length()-1
    return len(leaders)*i+bisect_right(leaders, n >> (i-5))-1


def integer_slots(edges, exponents, weights, first, top, *, even_only=False):
    """Exact dyadic arithmetic on test graphs. An edge contains a, b mod p and slot."""
    bottom = min(0, min(slot for a, b, slot in edges))
    assert max(slot for a, b, slot in edges) <= top
    if even_only:
        # The total number of edges bounds the coefficients in these finite controls.
        upper = len(edges)
    else:
        mass = sum(1 << (2*(slot-bottom)) for a, b, slot in edges)
        upper = (mass >> (-2*bottom))+1
    bits = (32*PRIME**2*upper).bit_length()
    mask = (1 << bits)-1
    fractional = -bottom*bits
    outputs = []
    for j in exponents:
        total = 0
        for a, b, slot in edges:
            left = weights[band(a, first)]*pow(a, j, PRIME) % PRIME
            right = pow(b, j, PRIME)
            total += (left*right) << (bits*(slot-bottom))
        integer = total >> fractional
        assert 8*(total-(integer << fractional)) < 1 << fractional
        assert integer.bit_length() <= (top+1)*bits
        # Both endpoints of the ±1/4 absolute-error interval round identically.
        assert (4*total+(1 << fractional)) >> (fractional+2) == integer
        assert (4*total+(3 << fractional)) >> (fractional+2) == integer
        value = 0
        step = 2 if even_only else 1
        for _ in range(0, top+1, step):
            value += integer & mask
            integer >>= bits*step
        outputs.append(value % PRIME)
    return outputs, upper, bits


def controls(exponents, weights):
    for m, count, cutoff, first in ((19, 64, 1024, 10), (27, 64, 1024, 10),
                                    (23, 2048, 32768, 15), (23, 32, 96, 6)):
        w = 1 << m
        limit = count*32//33
        cap = 3*limit*w
        stop = 1 << ((m+(3*count).bit_length()+1)//2)
        edges = []
        combined = []
        shorter = []
        short_cap = 3*(count*5//6)*w
        for a in range(cutoff+1, stop, 2):
            if a % 3 == 0:
                continue
            b = pow(a, -1, w)
            if b <= cutoff:
                continue
            if min(int(q) for q, e in fmpz(a*b).factor()) <= cutoff:
                continue
            parity = int(b % 3 == 1)-int(a % 3 == 2)
            delta = leader_index(cap//b, LEADERS)-leader_index(a, LEADERS)
            combined.append((a, b, 2*delta+parity))
            delta = leader_index(short_cap//b, FOUR)-leader_index(a, FOUR)
            shorter.append((a, b, 2*delta+parity))
            if a*b % 3 != 2:
                continue
            i = a.bit_length()-1
            r = a >> (i-5)
            slot = floor_log2(32*cap, r*b)-i
            edges.append((a, b % PRIME, slot))
        # Factor the entire label interval independently of the inverse calculation.
        counts = Counter()
        short_counts = Counter()
        for t in range(count):
            n = 1+w*(2+3*t)
            factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
            if min(q for q, e in factors) <= cutoff:
                continue
            assert prod(q**e for q, e in factors) == n
            divisors = [1]
            for q, e in factors:
                divisors = [a*q**h for a in divisors for h in range(e+1)]
            for a in divisors:
                if cutoff < a < stop and cutoff < n//a < w:
                    step = 1 << (a.bit_length()-6)
                    if (a-a%step)*(n//a) <= cap:
                        counts[n] += weights[band(a, first)]
                    lower = max(x*step for x in FOUR if x*step <= a)
                    if lower*(n//a) <= short_cap:
                        short_counts[n] += weights[band(a, first)]
        expected = [sum(weight*pow(n, j, PRIME) for n, weight in counts.items()) % PRIME
                    for j in exponents]
        observed, _, bits = integer_slots(edges, exponents, weights, first, count.bit_length()+2)
        assert observed == expected
        top = max(slot for a, b, slot in combined)
        merged, _, _ = integer_slots(combined, exponents, weights, first, top, even_only=True)
        assert merged == expected
        top = max(slot for a, b, slot in shorter)
        result, _, _ = integer_slots(shorter, exponents, weights, first, top, even_only=True)
        assert result == [sum(c*pow(n, j, PRIME) for n, c in short_counts.items()) % PRIME
                          for j in exponents]
        print("Toy depth, labels, pairs, negative, slot bits, combined", m, count, len(edges),
              sum(slot < 0 for a, b, slot in edges), bits, len(combined))


def archived(exponents, weights):
    mask = trial_support()
    assert int.from_bytes(mask[:2], "little") == 1 << 9
    records = verified_tile(mask)
    support = int.from_bytes(update_mask(records), "little")
    size = (support & ((1 << FOUR_LIMIT)-1)).bit_count()
    assert size == 4_524_306
    forecast(size)
    tile = set(records)
    previous = {(a, t) for t, a, _ in coefficient_records()}
    assert len(tile & previous) == 28
    assert {t for a, t in tile} & {t for a, t in previous} == (
        {t for a, t in tile & previous} | {13_566_674})
    expected = Counter()
    edges = []
    for a, t in sorted(tile | previous):
        h = 2+3*t
        rounded = a - a % (1 << 25)
        # Replacing h+1/W by h changes the floor only at a power of two.
        numerator, denominator = 3*LIMIT*a, rounded*h
        slot = floor_log2(numerator, denominator)
        if numerator << max(-slot, 0) == denominator << max(slot, 0):
            slot -= 1
        x = (1+BASE*h) % PRIME
        b = x*pow(a, -1, PRIME) % PRIME
        assert (slot >= 0) == (denominator < numerator)
        if denominator < numerator:
            expected[x] += 1
        edges.append((a, b, slot))
    assert sum(slot < 0 for a, b, slot in edges) == 15
    observed, upper, bits = integer_slots(edges, exponents, weights, 30, 22)
    assert observed == [weights[0]*sum(c*pow(x, j, PRIME) for x, c in expected.items()) % PRIME
                        for j in exponents]
    print("Archive pairs, active, upper mass, slot bits", len(edges), sum(expected.values()), upper, bits)
    print("Direct moment checks", len(exponents), "first and last", observed[0], observed[-1])


def bounds():
    assert 33*LIMIT <= 32*COUNT
    assert 3*COUNT < 1 << 28 and PRIME**2 < 1 << 58
    assert floor_log2(3*COUNT, 29) == 22
    coefficient = (EXPONENT+28)//30+26+58
    bits = coefficient+6
    assert bits == 11_073_184
    # Tail <= 2^-4 / (1-2^(2-bits)).
    assert bits > 4 and 23*bits == 254_683_232
    assert 2*(32*27-1)+1 == 1727 and 2*(32*23-1) == 1470
    assert (bits+2)*1728 == 19_134_465_408
    assert all(5*y <= 6*x for x, y in zip(FOUR, FOUR[1:]+(64,)))
    assert 6*FOUR_LIMIT <= 5*COUNT
    assert (bits+2)*216 == 2_391_808_176
    a, b = UPPER+3, UPPER+7
    assert fmpz(a).is_prime() and fmpz(b).is_prime() and a*b % 3 == 2
    assert a*b > 1 and (a*b).bit_length() < EXPONENT
    assert floor_log2(3*LIMIT, b) == -3
    exponent = bits*(EXPONENT-33)-EXPONENT-1
    assert exponent == 3_678_431_377_779_608
    print("Worst-case slot, integer bits, zero-mode lower exponent", bits, 23*bits, exponent)


if __name__ == "__main__":
    rng = Random(469762049)
    weights = [rng.randrange(PRIME) for _ in range(23)]
    weights[0] = 1
    exponents = [0, 1, 2, 222, PRIME-2, STRIDE, 32767*STRIDE]
    exponents.extend(rng.randrange(PRIME-1) for _ in range(12))
    bounds()
    controls(exponents, weights)
    archived(exponents, weights)
