"""Check when a prime can match two saved base-three powers up to rotation."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import gcd, prod

from flint import fmpz

import gfn_shift_four as grid
from gfn_cell_budget import PLAIN
from gfn_doubled_order import L, component
from gfn_order_remainders import retained


def physical_bounds():
    """Integer-only bounds for the two prime events on the physical strip."""
    assert L == 1 << 23 and grid.LOW > 1 << 35
    log_h_floor = 29*L - 480  # Even allowing nine components of 50 bits.
    assert (15_500+3)*(15_500+2+111) < log_h_floor
    assert 3*(5_000_000+2+9*L) < log_h_floor
    assert 35*2**19 > 2*L and log_h_floor > 5_000_002
    assert 4*L > 5_000_001+24
    assert all(retained(4, "gates", n) >= 2 for n in range(2, 10))
    assert all(n-retained(4, "gates", n) <= 2 for n in range(2, 9))
    assert retained(4, "gates", 9) == 6
    # The sole three-omission case has exactly one copy of each prime.
    smallest = prod([5, 7, 11, 13, 17, 19, 23, 29, 31])
    assert 2*smallest > grid.HIGH and 37*smallest > 11*grid.HIGH
    v = prod(component(r, 37)//r for r in (5, 7, 11))
    assert (4*L)*v*385 < grid.LOW*2**104
    assert (4*L)*2**74 < 35*2**104
    print("Lower exponent of H, three-omission V", log_h_floor, v)


def axis(low, high):
    values, rows = grid.axis(low, high)
    return [(x, tuple(r for r in row if r != 2)) for x, row in zip(values, rows, strict=True)]


def feasible_pairs(left, right, target):
    """Filter axes by prime support, then check the actual whole-power omissions."""
    available = {int(r) for r, _ in fmpz(target).factor() if r > 3}
    sizes = [n for n in range(2, 10) if retained(4, "gates", n) <= len(available)]
    if not sizes:
        return
    omit = max(n-retained(4, "gates", n) for n in sizes)

    def eligible(rows):
        for x, row in rows:
            extra = set(row)-available
            if len(extra) <= omit:
                yield x, row, extra

    for (x, a, extra_a), (y, b, extra_b) in product(eligible(left), eligible(right)):
        if x*y > grid.ENDS[-1] or len(extra_a | extra_b) > omit:
            continue
        powers = Counter(a+b)
        size = len(powers)
        if size not in sizes or gcd(*powers.values()) != 1:
            continue
        parts = sorted((r**v, r) for r, v in powers.items())
        cut = size-retained(4, "gates", size)
        radical = prod(r for _, r in parts[cut:])
        if target % radical == 0:
            yield x*y


def physical_pairs():
    left = axis(237377, 247389)
    right = axis(219468, 228725)
    assert max(max(row) for _, row in left+right) <= 2017
    savings = {}
    for q in range(1, 24):
        for sign in (-1, 1):
            for xy in feasible_pairs(left, right, (1 << q)+sign):
                savings.setdefault(xy, 23-q)
    record = "\n".join(f"{xy}:{steps}" for xy, steps in sorted(savings.items()))
    digest = sha256(record.encode()).hexdigest()
    print("Raw eligible hits, steps by row, digest", len(savings), sorted(Counter(savings.values()).items()), digest)
    assert digest == "6b491e89a95e41f33c7a6da773495011386d3d04790d15b342a82c653eeeea63"
    steps = sum(savings.values())
    print("Total possible plain steps and T4 seconds", steps, PLAIN*steps)


def matches(n, b, length, exponent, counts):
    """Every nontrivial signed pair, including a pure rotation and self-inversion."""
    rotations = {pow(b, c, n) for c in range(2*length)}
    assert len(rotations) == 2*length
    prior = [(0, 1)]
    value = 1
    for k in reversed(range(exponent.bit_length())):
        e = exponent >> k
        value = value*value % n
        if e & 1:
            value = 3*value % n
        assert value == pow(3, e, n)
        # e-f for f=0 and ±earlier exponents, plus e-(-e).
        prior.append((-e, value))
        counts["comparisons"] += len(prior)
        for other, inverse in prior:
            if value*inverse % n in rotations:
                delta = e-other
                assert delta > 0 and pow(3, delta, n) in rotations
                yield k, delta
        prior.append((e, pow(value, -1, n)))


def check_case(d, shift, length, copies, drop, prime, parts, counts):
    b = d << shift
    n = b**length+1
    f = 1 << (shift*length)
    a = 2*length
    omitted = prod(u for u, _ in parts[:drop])
    kept = [r for _, r in parts[drop:]]
    radical = prod(kept)
    w = radical**copies
    h = d**length//w
    exponent = (n-1)//(2*w)
    assert 2*exponent == f*h and 2*w*exponent == n-1
    root = pow(3, exponent, n)
    sign = pow(root, w, n)
    assert sign == pow(3, (n-1)//2, n)
    sides = [pow(root, w//(r**copies), n) for r in kept]
    assert sides == [pow(3, (n-1)//(2*r**copies), n) for r in kept]
    side_pass = n-1 not in sides
    group = "composite"
    if prime:
        assert sign == n-1
        group = "pass" if side_pass else "other prime"
    counts[group] += 1
    divisor = omitted**length
    early = any_hit = False
    for k, delta in matches(n, b, length, exponent, counts):
        any_hit = True
        too_early = (radical << k) > a
        if too_early and h > (2*divisor)**3:
            early = True
        if not prime or not side_pass:
            continue
        counts["matched comparisons on pass"] += 1
        assert delta % ((f//a)*radical*(h//divisor)) == 0
        if delta % h:
            assert h <= (2*divisor)**3
            counts["wrong D=1"] += h > 8
        else:
            assert not too_early and (delta//h) % ((f//a)*radical) == 0
    counts[group+" with match"] += any_hit
    counts[group+" early"] += early


def omission_controls():
    # A nonzero plain term. Dropping D or the last cut gives a false bound.
    h, divisor, t = 9, 3, 8
    delta = 3*h-(h >> 1)+1
    assert delta % (t*(h//divisor)) == 0 and delta % h != 0
    assert max(2**2, 2*divisor) < h <= (2*divisor)**2

    # A literal match on a reduced prime with every odd component omitted.
    b = 920
    n = b**2+1
    h = (b//8)**2
    delta = 2*(h >> 12)+(h >> 2)
    assert fmpz(n).is_prime() and pow(3, (n-1)//2, n) == n-1
    assert pow(3, delta, n) == pow(b, 3, n) and delta % h != 0
    assert h > 3**3


def reduced_checks():
    panels = defaultdict(Counter)
    for d in range(161, 600, 2):
        if d % 3 == 0:
            continue
        parts = sorted((int(r)**v, int(r)) for r, v in fmpz(d).factor())
        for shift, length in product((2, 4), (4, 8)):
            prime = bool(fmpz((d << shift)**length+1).is_prime())
            for copies, drop in product((1, 2), (0, 1)):
                check_case(d, shift, length, copies, drop, prime, parts, panels[length])
    for length, counts in panels.items():
        assert counts["pass"] and counts["composite"] and not counts["pass early"]
        print("Omitted-component mutation failures in raw pairs", counts["wrong D=1"])
        print("Reduced L, schedule counts", length, dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    physical_bounds()
    physical_pairs()
    omission_controls()
    reduced_checks()
