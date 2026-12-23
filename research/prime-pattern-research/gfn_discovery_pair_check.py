"""One positive-power final scan for two adjacent mixed verification spans."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations
from math import gcd
from random import Random

import gmpy2 as mp

from gfn_checks import SPAN
from gfn_discovery import MIXED
from gfn_discovery_middle_reference import HEAD, PREFIX
from gfn_discovery_parity_schedule import N, plan
from gfn_joint_rows import joint, maximum_correction, rhs_cost


INSIDE = (SPAN-1)//MIXED
FIRST = SPAN-INSIDE*MIXED
SHIFT = FIRST+INSIDE
LIMIT = maximum_correction(MIXED, 1, FIRST, INSIDE)
RUN = 51
LINK = 65


@dataclass(frozen=True)
class Witness:
    seed: int
    end: int
    acc: int
    correction: int


def scan(left, right, modulus):
    """Compute the telescoped right side. Include both cache constructions."""
    if left.end != right.seed:
        raise ValueError("mismatched shared checkpoint")
    correction = left.correction+right.correction
    assert 0 <= correction <= 2*LIMIT
    factors = {SHIFT: [left.seed]}
    squares, products = 0, 1

    def insert(x, length, bottom, width):
        nonlocal squares, products
        saved, size = x, 1
        for bit in bin(width)[3:]:
            saved = pow(saved, 1 << size, modulus)*saved % modulus
            squares += size
            products += 1
            size *= 2
            if bit == "1":
                saved = saved*saved*x % modulus
                size += 1
                squares += 1
                products += 1
        assert size == width
        copies, tail = divmod(length, width)
        for j in range(1, copies+1):
            factors.setdefault(bottom+length-j*width, []).append(saved)
        for j in range(tail):
            factors.setdefault(bottom+j, []).append(x)

    insert(left.acc*right.acc % modulus, MIXED-1, 1, RUN)
    insert(left.end, SHIFT, 0, LINK)
    top = max(max(factors), correction.bit_length()-1)
    result = None
    for j in range(top, -1, -1):
        multiplier = 3 if correction >> j & 1 else 1
        if result is not None:
            result = result*result*multiplier % modulus
            squares += 1
        elif multiplier == 3:
            result = 3 % modulus
        for factor in factors.get(j, ()):
            if result is None:
                result = factor
            else:
                result = result*factor % modulus
                products += 1
    return result, squares, products


def reference(left, right, modulus):
    h, q = 1 << SHIFT, (1 << MIXED)-2
    return (pow(left.acc, q, modulus)*pow(right.acc, q, modulus)
            *pow(left.seed, h, modulus)*pow(right.seed, h-1, modulus)
            *pow(3, left.correction+right.correction, modulus)) % modulus


def max_cost():
    old = rhs_cost(MIXED, 1, SHIFT, LIMIT, True)
    assert old == (2295, 42)
    w = Witness(7, 7, 9, LIMIT)
    combined = scan(w, w, 1009)[1:]
    assert combined == (2295+1+64, 42+1+44)
    return old, combined


def physical():
    rng = Random(20261222961)
    old, peak = max_cost()
    tests = 0
    for modulus in (8, 25, 35, 1009, 1009*1013, 1_000_000_007):
        for correction in (0, 1, LIMIT, 1 << SHIFT, rng.randrange(LIMIT)):
            for middle in (0, 1, 5, rng.randrange(modulus)):
                left = Witness(rng.randrange(modulus), middle, rng.randrange(modulus), correction)
                right = Witness(middle, rng.randrange(modulus), rng.randrange(modulus), correction)
                value, s, p = scan(left, right, modulus)
                assert value == reference(left, right, modulus)
                assert s <= peak[0] and p <= peak[1]
                tests += 1
    try:
        scan(left, Witness(middle+1, 0, 0, 0), modulus)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted a replacement checkpoint")
    print("Physical scan probes, old per scan and new combined", tests, old, peak)


def real_prefix():
    """Use only the needed leading bits. Verify both directions and a pinned digest."""
    base = plan().radix
    assert base % 484 == 0
    bits = 1+2*SPAN
    heads = []
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=bits+160, round=direction):
            power = mp.mpfr(base)**N / (2*(base//484)**2*11**11)
            mantissa, exponent = power.as_mantissa_exp()
            assert mantissa.bit_length()+exponent == 332_504_891
            heads.append(mantissa >> (mantissa.bit_length()-bits))
    high, other = heads
    assert high == other and high.bit_length() == bits
    assert sha256(bin(int(high >> (bits-HEAD)))[2:].encode()).hexdigest() == PREFIX
    for modulus in (1009, 10007, 1_000_000_007, 1009*1013):
        state = 3
        remaining = 2*SPAN
        records = []
        for _ in range(2):
            seed = state
            simple = weighted = 1
            c0 = c1 = 0
            for j in range(INSIDE+1):
                width = MIXED if j else FIRST
                remaining -= width
                word = int(high[remaining:remaining+width])
                state = pow(state, 1 << width, modulus)*pow(3, word, modulus) % modulus
                c0 += word
                c1 = 2*c1+word
                if j < INSIDE:
                    simple = simple*state % modulus
                    weighted = weighted*weighted*state % modulus
            assert joint(simple, seed, 0, FIRST, MIXED, c0, modulus, True) == state
            assert joint(weighted, seed, 1, SHIFT, MIXED, c1, modulus, True) == state
            records.append(Witness(seed, state, weighted, c1))
        assert remaining == 0
        assert scan(*records, modulus)[0] == reference(*records, modulus) == state
        assert mp.powmod(3, high, modulus) == state
        print("Adjacent real spans, modulus and terminal", modulus, state)


def classifications():
    """Check the separate two-unweighted-row obstruction on every small spacing."""
    tested = failures = 0
    for length in range(1, 36):
        for p in range(1, length+1):
            for q in range(p, length+1):
                gap = q-p
                possible = q == length
                if gap and p%gap == 0:
                    k = p//gap
                    possible |= k >= 2 and length <= (2*q if k in (2, 3) else 2*p)
                valid = True
                for u, t in combinations(range(length), 2):
                    a, b = sorted(w*(t//w-u//w) for w in (p,q))
                    if a and (a == b or a%(b-a)):
                        # An explicit missed error in an additive cyclic group.
                        m = (1 << (b-a))-1 if b > a else (1 << (t+1))-1
                        defect = -pow(2, t-u-a, m) % m
                        assert all((2**(t%w)+defect*2**(u%w))%m == 0 for w in (p,q))
                        assert (2**t+defect*2**u)%m != 0
                        valid = False
                        failures += 1
                        break
                assert valid == possible
                tested += 1
    print("Unweighted spacing triples and explicit failures", tested, failures)


def component_orders(modulus):
    orders = []
    for p in range(2, modulus+1):
        component = 1
        while modulus%p == 0:
            component *= p
            modulus //= p
        if component > 1:
            orders.append(component)
    return orders


def tiny():
    """Arbitrary observed samples over two spans with one interior in each."""
    counts = Counter()
    # Widths 2, 3 and 2, 3. Exponents 4 and 8 on the seed, 7 and 6 on the interior.
    for m in (4, 5, 7, 8, 10, 14, 25):
        components = component_orders(m)
        for seed in range(m):
            a = (1, 5)
            b = (2, 3)
            chunks = a+b
            clean = [seed]
            for i, c in enumerate(chunks):
                clean.append(pow(clean[-1], (4, 8)[i%2], m)*pow(3, c, m) % m)

            def paths(values, cost):
                j = len(values)-1
                if j == 4:
                    yield values, cost
                    return
                step = pow(values[-1], (4, 8)[j%2], m)*pow(3, chunks[j], m) % m
                yield from paths(values+[step], cost)
                if cost < 2:
                    for damaged in range(m):
                        if damaged != step:
                            yield from paths(values+[damaged], cost+1)

            for (_, x, middle, y, end), transition_cost in paths([seed], 0):
                counts["paths"] += 1
                local_a = middle == seed**4*x**7*3**sum(a) % m
                local_b = end == middle**4*y**7*3**sum(b) % m
                second_a = middle == seed**8*x**6*3**7 % m
                second_b = end == middle**8*y**6*3**7 % m
                pair = end == seed**8*(x*y)**6*middle**7*3**14 % m
                if transition_cost == 0:
                    assert local_a and local_b and second_a and second_b and pair
                # Every false equality requires a distinct fault to turn it into acceptance.
                individual = (not local_a)+(not local_b)+(not second_a)+(not second_b)
                grouped = (not local_a)+(not local_b)+(not pair)
                if not middle or not end:
                    counts["nonzero guard"] += grouped == 0
                    continue
                if transition_cost+min(individual, grouped) > 2:
                    continue
                counts["normal accepts"] += 1
                for component in components:
                    if gcd(end, component) == 1:
                        assert end%component == clean[-1]%component
                        assert gcd(seed*middle, component) == 1
                    else:
                        assert end%component == 0
                        counts["saturated components"] += 1

    # Two transition errors in A cancel locally. Only the paired row detects them.
    m = 11
    x = 2
    middle = x**7 % m
    y, end = pow(middle, 4, m), pow(middle, 32, m)
    assert middle == x**7 % m and end == middle**4*y**7 % m
    assert end != (x*y)**6*middle**7 % m and end != 1
    # Disabling the local row permits two errors with the second row exact.
    middle = x**6 % m
    y, end = pow(middle, 4, m), pow(middle, 32, m)
    assert end == (x*y)**6*middle**7 % m and end != 1 and middle != x**7 % m
    assert all(counts.values())
    print("Two-span scalar paths", dict(counts), "negative controls", 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    physical()
    tiny()
    classifications()
    real_prefix()
