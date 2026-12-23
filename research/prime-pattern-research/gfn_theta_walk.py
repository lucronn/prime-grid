"""Single-coefficient path tests and exact fixed-target boundary controls."""

from collections import Counter
from itertools import product
from math import comb, isqrt


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def quadratic_sums():
    # P_n(1,t) for X+Y=1, XY=t, from P_n=P_{n-1}+t P_{n-2}.
    previous, current = 0, 1
    cases = 0
    for n in range(1, 512):
        if n % 2:
            predicted = sum((comb(n-k-1, k) % 2) << k for k in range(n//2+1))
            assert current == predicted
            cases += n//2+1
        previous, current = current, current ^ (previous << 1)
    print("Quadratic coefficients", cases)


def multiply(x, y, mask):
    if x.bit_count() > y.bit_count():
        x, y = y, x
    value = 0
    while x:
        bit = x & -x
        value ^= y << (bit.bit_length()-1)
        x ^= bit
    return value & mask


def power(x, n, mask):
    value = 1
    while n:
        if n % 2:
            value = multiply(value, x, mask)
        x = multiply(x, x, mask)
        n //= 2
    return value


def unary_columns(limit):
    mask = (1 << (limit+1))-1
    delta = sum(1 << (m*m) for m in range(1, isqrt(limit)+1, 2))
    step = power(delta, 8, mask)
    value = delta
    for _ in range(1, limit+1, 8):
        yield value
        value = multiply(value, step, mask)


def trace_cusp():
    totals = Counter()
    for n in range(17, 258, 8):
        k = 1 << (2*n).bit_length()
        mask = (1 << (k+1))-1
        columns = list(unary_columns(n))
        for g in (1, 1 << isqrt(n).bit_length()):
            trace = 0
            for m in range(1, 2*g, 2):
                branch = sum(1 << (i*i) for i in range(-isqrt(k), isqrt(k)+1)
                             if (i-m) % (4*g) == 0)
                trace ^= power(branch, k-n, mask)
            for series in columns:
                actual = multiply(trace, series, mask) >> k
                expected = (series >> n) & 1
                if g == 1:
                    totals["coarse misses"] += actual ^ expected
                else:
                    assert actual == expected
                    totals["cusp tests"] += 1
    assert totals["coarse misses"]
    print("Signed-lift tests", dict(totals))


SPREAD = tuple(sum(((byte >> j) & 1) << (4*j) for j in range(8)).to_bytes(4, "little")
               for byte in range(256))


def fourth_power(value):
    octets = value.to_bytes((value.bit_length()+7)//8, "little")
    return int.from_bytes(b"".join(SPREAD[byte] for byte in octets), "little")


def paths(n, half, check_steps=False):
    """Cost polynomials for each initial state, keeping only the queried range."""
    limit = (n-1)//8
    mask = (1 << (limit+1))-1
    child_mask = (1 << (limit//4+1))-1
    table = [1]
    children = [1]
    transitions = Counter()
    cutoff = valuation(half) if check_steps else 0
    for c in range(1, limit+1):
        parent = 0
        # Only the low bits of half+c can enter a subset at most c//2.
        choices = (half+c) & ((1 << (c//2).bit_length())-1)
        s = 0
        while s <= c//2:
            child = c//2-s
            if check_steps and c % 2 == 0:
                if valuation(c) <= cutoff:
                    assert child and valuation(child) == valuation(c)-1
                else:
                    assert child % (1 << cutoff) == 0
                    transitions["above-cutoff exceptions"] += (child == 0 or
                                                              valuation(child) != valuation(c)-1)
            if check_steps:
                transitions["transitions"] += 1
            if child <= limit//4:
                parent ^= children[child]
            if s == choices:
                break
            s = (s-choices) & choices
        value = (parent << c) & mask
        table.append(value)
        if c <= limit//4:
            children.append(fourth_power(value & child_mask))
    return table, transitions


def aggregate(table):
    total = 0
    for row in table:
        total ^= row
    return total


def maximum(c):
    result, weight = 0, 1
    while c:
        result += weight*c
        weight *= 4
        c //= 2
    return result


def compare():
    limit = 4097
    columns = list(unary_columns(limit))
    no_shift = aggregate(paths(limit, 0)[0])
    greedy = sum(1 << maximum(c) for c in range(1 << 6) if maximum(c) <= limit//8)
    totals = Counter()
    for n in range(1033, limit+1, 8):
        width = n//8+1
        actual = aggregate(paths(n, (n-1)//2)[0])
        truth = sum(((columns[j] >> n) & 1) << (width-1-j) for j in range(width))
        assert actual == truth
        mask = (1 << width)-1
        totals["cases"] += width
        totals["ones"] += actual.bit_count()
        totals["no shift"] += ((no_shift ^ truth) & mask).bit_count()
        totals["greedy"] += ((greedy ^ truth) & mask).bit_count()
    assert totals["no shift"] and totals["greedy"]
    print("Fresh degree pairs", dict(totals))


def family():
    counts = Counter()
    for h in range(3, 8):
        for w in (1, 3, 5):
            x = w << h
            if x > 256:
                continue
            n = x*x+1
            table, transitions = paths(n, (n-1)//2, check_steps=True)
            counts.update(transitions)
            counts["rows"] += 1
            signature = 0
            for c, series in enumerate(table[1:], 1):
                a = valuation(c)
                if a % 2 == 0:
                    continue
                j = (a+3)//2
                if j >= h:
                    continue
                cost = x*x//8-(1 << a)
                if (series >> cost) & 1:
                    assert c >> a & 3 == 1
                    signature ^= 1 << j
                    counts["odd cells"] += 1
            reference = 0
            for leg in range(2, x+1, 2):
                residual = n-leg*leg
                if isqrt(residual)**2 == residual:
                    j = valuation(leg)
                    reference ^= 1 << j
                    if j < h:
                        counts["interior"] += 1
                    if (1 << (2*h-1)) > x+1 and j >= h:
                        assert leg == x
            assert signature == reference & ((1 << h)-1)
            for j in range(2, h):
                cost = x*x//8 - (1 << (2*j-3))
                counts["levels"] += 1
                for c, series in enumerate(table):
                    if series >> cost & 1:
                        assert valuation(c) == 2*j-3
                        assert c >> (2*j-3) & 3 == 1
    assert counts["above-cutoff exceptions"]
    print("Joint histogram", dict(counts))


def lift(y, a, bits):
    """Invert (2^a-1)u + 2^a S(u) modulo a power of two."""
    u = 0
    for b in range(bits):
        difference = ((u+maximum(u)) << a)-u-y
        if (difference >> b) & 1:
            u |= 1 << b
    return u


def boundary():
    totals = Counter()
    for a in range(1, 10):
        for bits in range(1, 12):
            for u in range(1, 1 << bits, 2):
                y = ((u+maximum(u)) << a)-u
                assert lift(y % (1 << bits), a, bits) == u
                totals["lifts"] += 1

    for a in range(1, 6):
        for u in range(1, 8, 2):
            for digits in product(range(4), repeat=a):
                c, cost = u, 0
                for k in reversed(digits):
                    c = 2*c+k
                    cost = 4*cost+c
                minimum = ((1 << a)-1)*(u << a)
                assert cost >= minimum and (cost == minimum) == (not any(digits))
                totals["prefixes"] += 1

    for j, h, w in product((2, 3), range(9, 15), (1, 3, 5)):
        x = w << h
        half = x*x//2
        a = 2*j-3
        target = (x*x-4**j)//8
        p = x.bit_length()-1-a
        if not 8 <= p < 2*h-2:
            continue
        width = 1 << (p-5)
        stop = 1 << (p+1)
        choice = (1 << p)-width
        for bits in range(1, p-5-a+1):
            residue = lift(target >> a, a, a+bits)
            found = 0
            for u in range(stop-width, stop):
                prefix = ((1 << a)-1)*(u << a)
                left, rem = divmod(target-prefix, 4**a)
                high = maximum(u)
                if rem or (left-high) % (1 << bits):
                    continue
                assert u % (1 << (a+bits)) == residue and u % 2
                assert choice & (half+u) == choice and choice <= u//2
                low = u+4*maximum(u//2-choice)
                assert low < left < high and (left-low) % (1 << bits) == 0
                assert prefix+left*4**a == target
                found += 1
            assert found == width >> (a+bits)
            totals["boundary panels"] += 1
            totals["states"] += found

    j = 1 << 25
    a = 2*j-3
    bits = 20_000_000
    p_min = 166_096_403-a
    p_max = 166_596_419-a
    assert 8 <= p_min and p_max < 2*100_663_296-2
    exponent = p_min-5-a-bits
    assert exponent > 10_000_000
    print("Boundary checks", dict(totals), "physical exponent", exponent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    quadratic_sums()
    trace_cusp()
    compare()
    family()
    boundary()
