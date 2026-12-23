"""Count a disjoint family of true gated divisor pairs on one structured label."""

from bisect import bisect_right
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from proth_eta_histogram import COUNT, EXPONENT, direct, pack


LABEL = 174_762
WIDTH = 5170
CORE_TAIL = 137_438_952_911
EXTRA_TAIL = 9_227_086_599_450_263_552
TOTAL_TAIL = CORE_TAIL+EXTRA_TAIL
UNRESTRICTED_TAIL = (1 << 70)-561

# The first 37 entries are the complete set of primes through 2^28
# on this label, using the separate smooth-part count in proth_eta_products.
CORE = (5, 13, 29, 37, 109, 113, 757, 1429, 2269, 4729, 11897, 14449, 21277,
        52009, 83273, 115837, 124909, 127657, 148933, 246241, 279073, 749449,
        1003913, 3515269, 3618757, 5299669, 10527961, 13088629, 17576341,
        20235097, 20783953, 73820629, 84366433, 106979941, 147641257,
        168410989, 196079617)
LARGER = (295282513, 727660477, 3290290849, 4271050621, 4977454861,
          32013545677, 40388473189, 57096154613, 62761594873, 87772726693,
          118750098349, 1031790917557, 3034470734569)
PRIMARY_SHA = "fa816510d57f0db04316a8a648d61582cd0c47243958966c0f601585d9f1b998"


def factors():
    """Strip earlier divisors from each signed factor of 2^(2d)+1."""
    exponent = EXPONENT+19
    assert exponent == 2*3**4*7*197*1487
    assert 2+3*LABEL == 1 << 19
    values = list(CORE+LARGER)
    used = prod(values)
    primary = used
    for d in range(189, 6001, 2):
        if (exponent//2) % d:
            continue
        for sign in (-1, 1):
            value = (1 << d)+sign*(1 << ((d+1)//2))+1
            common = gcd(value, used)
            while common > 1:
                value //= common
                common = gcd(value, used)
            assert value > 1
            used *= value
            values.append(value)
            if d <= 591 or (d == 1379 and sign == 1):
                primary *= value
    values.sort()
    assert len(values) == 70 and tuple(values[:37]) == CORE
    assert primary == prod(values[:59])
    assert max(CORE) < 1 << 28 < values[37]
    for q in CORE:
        assert all(q % d for d in range(3, isqrt(q)+1, 2))
        assert (pow(2, exponent, q*q)+1) % (q*q)
    previous = 1
    for q in values:
        assert q > 1 and gcd(q, previous) == 1
        assert pow(2, exponent, q) == q-1
        previous *= q
    return values


def small_products():
    products = [1]
    for q in CORE:
        products += [a*q for a in products if a*q < 3*COUNT]
    assert len(set(products)) == len(products) == 561
    assert max(products) == 200_271_565
    return len(products)


def group_count(weights, budget):
    counts = [1]+[0]*budget
    for weight in weights:
        for cost in range(budget, weight-1, -1):
            counts[cost] += counts[cost-weight]
    return sum(counts)


def split_count(weights, budget):
    """Count the same groups by independently listing two sets of subset sums."""
    def sums(items):
        costs = [0]
        for weight in items:
            costs += [c+weight for c in costs if c+weight <= budget]
        return sorted(costs)

    left = sums(weights[:16])
    return sum(bisect_right(left, budget-c) for c in sums(weights[16:]))


def verify():
    values = factors()
    small = small_products()
    assert len(CORE) == 37 and (1 << len(CORE))-small == CORE_TAIL
    primary = prod(values[:59])
    assert primary.bit_length() == 4171
    raw = primary.to_bytes((primary.bit_length()+7)//8, "little")
    assert sha256(raw).hexdigest() == PRIMARY_SHA
    assert pow(2, EXPONENT+19, primary) == primary-1
    assert (1 << 59)-small == 576_460_752_303_422_927
    core = prod(CORE)
    weights = [(q*q).bit_length() for q in values[len(CORE):]]
    budget = 2*WIDTH-(core*core).bit_length()
    assert budget == 9066 and sum(weights[:59-len(CORE)]) == 7077
    groups = group_count(weights, budget)
    assert groups == split_count(weights, budget) == 67_135_892
    assert (groups-1)*(1 << len(CORE)) == EXTRA_TAIL
    assert groups*(1 << len(CORE))-small == TOTAL_TAIL > 1 << 63
    full_width = prod(values).bit_length()
    assert full_width == 28_271 and EXPONENT-full_width > 166_096_418
    assert (1 << len(values))-small == UNRESTRICTED_TAIL
    assert UNRESTRICTED_TAIL-TOTAL_TAIL > 0 and (UNRESTRICTED_TAIL-TOTAL_TAIL) % 2 == 0
    assert EXTRA_TAIL % 2 == 0 and TOTAL_TAIL % 2 == 1
    rows = direct([LABEL])
    assert pack(rows).hex() == "1404808000010000040000010000000800002000000000000400000001000000"
    print("Core, primary and extended tail", CORE_TAIL, (1 << 59)-small, TOTAL_TAIL)
    print("Optional groups, extra pairs, extra parity", groups, EXTRA_TAIL, EXTRA_TAIL % 2)
    print("Tail bins", pack(rows).hex())


if __name__ == "__main__":
    start = process_time()
    verify()
    print("CPU seconds", round(process_time()-start, 3))
