"""Finite controls for threshold-only reads of a common rational number."""

from collections import Counter
from itertools import product
from math import gcd, lcm

from flint import arb, ctx

from prime_norm_window_heat import Row, word


def order(base, modulus):
    """Tiny periods for the exact controls."""
    if modulus == 1:
        return 1
    value = base % modulus
    length = 1
    while value != 1:
        value = value*base % modulus
        length += 1
    return length


def near_return(slope, modulus, size):
    seen = {}
    for i in range(size+1):
        box = (slope*i % modulus)*size//modulus
        if box in seen:
            step = i-seen[box]
            distance = slope*step % modulus
            assert min(distance, modulus-distance)*size < modulus
            return step
        seen[box] = i
    raise AssertionError("missing return")


def response(phases, weights, modulus, width, offset):
    levels = 1 << width
    digits = tuple(x*levels//modulus for x in phases)
    packed = (offset+sum(x*w for x, w in zip(phases, weights))) % modulus
    digit = (2*levels*packed+modulus)//(2*modulus) % levels
    return digits, digit


def toy_cases():
    stats = Counter()
    for depth, cofactor, extra, step_multiplier in product((1, 2), (1, 5, 7, 11, 65), (0, 1, 2, 4), (1, 2)):
        step = 8*3**depth
        r = depth+1
        exponent = 2*r+extra
        modulus = cofactor*3**exponent
        base = pow(2, step, modulus)
        shift = order(base, cofactor)*3**extra
        minimal = order(base, modulus//gcd(base-1, modulus))
        assert shift % minimal == 0
        period = order(base, modulus)
        assert period % minimal == 0
        assert minimal == lcm(order(base, cofactor//gcd(base-1, cofactor)), 3**extra)
        row = Row(61, step*step_multiplier, 2)
        labels = word([row], 2)
        weights = [w for _, w in labels]
        if cofactor == 7:
            weights[-1] *= -1
        for stride in sorted({minimal, shift, period}):
            bits = 4
            power = extra+2
            start = stride//2
            numerator = -13 if step_multiplier == 2 else 17
            def direct(x):
                anchor = start+stride*x
                return tuple(numerator*pow(2, n+step*anchor-bits-power, modulus) % modulus
                             for n, _ in labels)

            left = direct(0)
            slope = (direct(1)[0]-left[0]) % modulus
            if stride == period:
                assert slope == 0
            stats["nonconstant"] += slope != 0
            # A block shorter than 27 also exercises nonzero angular drift.
            size = 11
            skip = near_return(slope, modulus, size)
            bound = 251
            offset = modulus//5
            tape = []
            for x in range(bound):
                actual = direct(x)
                assert actual == tuple((p+x*slope) % modulus for p in left)
                stats["phases"] += len(actual)
                digits, total = response(actual, weights, modulus, bits, offset)
                anchor = start+stride*x
                large = modulus << (bits+power)
                high = [numerator*pow(2, n+step*anchor, large) % large for n, _ in labels]
                assert tuple(v//(modulus << power) for v in high) == digits
                whole = sum(v*w for v, w in zip(high, weights))+(offset << (bits+power))
                assert ((2*whole+(modulus << power))//(modulus << (power+1))) % (1 << bits) == total
                tape.append((digits, total))
            covered = set()
            for residue in range(skip):
                block = list(range(residue, bound, skip))
                for i in range(0, len(block), size):
                    part = block[i:i+size]
                    seen = [tape[j] for j in part]
                    choices = [(sum((j+1)*x for j, x in enumerate(ds))+v) % 4 for ds, v in seen]
                    cuts = sum(a != b for a, b in zip(seen, seen[1:]))
                    changes = sum(a != b for a, b in zip(choices, choices[1:]))
                    endpoints = 2**bits*(len(weights)+abs(sum(weights)))
                    assert changes <= cuts <= 2*endpoints
                    stats["choice changes"] += changes
                    stats["segments"] += 1+cuts
                    stats["clipped"] += len(part) < size
                    covered.update(part)
            assert covered == set(range(bound))
            stats["tapes"] += 1
        for desc, bad in (("omit extra", order(base, cofactor)), ("omit cofactor", 3**extra)):
            multiplier = pow(base, bad, modulus)
            increment = multiplier-1
            fails = any(increment*pow(2, n-row.start, modulus) % modulus != increment % modulus
                        for n, _ in labels)
            stats[desc] += fails or increment**2 % modulus != 0
    print("floor phases", dict(stats))
    assert all(stats[k] for k in ("omit extra", "omit cofactor", "clipped",
                                  "nonconstant", "choice changes"))


def physical():
    with ctx.workprec(144):
        ln2 = arb(2).log()
        ln3 = arb(3).log()
        max_three = 2*69863451+170000000*ln2/ln3
        assert 246984960 < max_three < 246984961
        ratio = (arb(172000000)/(25*(2**25-1))).exp()/arb(".03225094861")
        assert ratio < 40
        assert 6033+6053+2 < 12200
        assert 170000000+2*1000000 == 172000000
        assert 980000+12203-1000000 < -7790
        for length in (2000000, 980000, 2076):
            cap = arb(80)/(length*ln2)+arb(2)**-32
            print("progression bits", length, "prime upper", float(cap), "seven", float(7*cap))
            limit = arb(".001") if length > 2076 else arb(".390")
            assert 7*cap < limit
        assert 32000000+65537*2136 <= 172000000
        assert 2076+20-2136 <= -40


if __name__ == "__main__":
    toy_cases()
    physical()
