"""Centered Dickson criterion for the unitary determinant-58 layers."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement
from math import gcd
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyphase import logarithm, row, valuation
from proth_diffusion_fareypool import FIRST, SIZE
from proth_diffusion_fareywhole import lift, points


def multiply(a, b, cap):
    """Carryless multiplication through degree cap, inclusive."""
    out = 0
    if a.bit_count() > b.bit_count():
        a, b = b, a
    while a:
        bit = a & -a
        out ^= b << (bit.bit_length()-1)
        a ^= bit
    return out & ((1 << (cap+1))-1)


@cache
def dickson(n):
    """D_n as a bit set of nonzero powers, for small regression inputs."""
    if n < 2:
        return 2*n
    half = n//2
    if n % 2 == 0:
        return multiply(dickson(half), dickson(half), n)
    return multiply(dickson(half), dickson(half+1), n) ^ 2


def magnitude(n, period):
    return min(n % period, -n % period)


def centered(phases, q):
    """Exact coefficient without the mass or small-gap tests."""
    product = 1
    for n in phases:
        product = multiply(product, dickson(magnitude(n, 4*q)), 2*q)
    return product >> (2*q) & 1


def classify(phases, q):
    """Weights truncated at 4q suffice to classify all cases."""
    mass = 0
    largest = 0
    for n in phases:
        weight = n & -n if n else 4*q
        mass += weight
        largest = max(largest, weight)
    if largest > q or mass >= 4*q:
        return "previous zero", 0
    if mass > 2*q:
        return "additional zero", 0
    if mass == 2*q:
        return "boundary one", 1
    if mass == 2*q-2:
        return "gap two", sum(n % 8 in (3, 5) for n in phases) % 2
    return "larger gap", None


def shortened(phases, q):
    """Factor out the leading powers, then keep only the required low residues."""
    weights = [n & -n if n else 4*q for n in phases]
    gap = 2*q-sum(weights)
    if gap < 0:
        return 0
    period = 2 << gap.bit_length()
    product = 1
    for n, w in zip(phases, weights):
        if 2*w > gap:
            continue
        factor = dickson(magnitude(n, period)) >> w
        product = multiply(product, factor, gap)
    return product >> gap & 1


def subsets(phases):
    sums = [0]
    for n in phases:
        sums += [a+n for a in sums]
    return sums


def cyclic_cases():
    stats = Counter()
    shifts = Counter()
    for q, maximum in ((1, 8), (2, 6), (4, 5), (8, 5), (16, 4)):
        period = 4*q
        for size in range(2, maximum+1):
            for prefix in combinations_with_replacement(range(period), size-1):
                last = -sum(prefix) % period
                if last < prefix[-1]:
                    continue
                phases = prefix+(last,)
                counts = Counter(a % period for a in subsets(phases))
                assert counts[q] == counts[3*q]
                expected = counts[q] % 2
                assert centered(phases, q) == shortened(phases, q) == expected
                category, answer = classify(phases, q)
                if answer is not None:
                    assert answer == expected
                stats[category] += 1
                shifts[(sum(phases)//period) % 2] += 1
    print("Cyclic multisets, classes and shifts", sum(stats.values()), dict(stats), dict(shifts))


def witness(b):
    R = 1 << b
    return 1, 1+8*R, 1+16*R, -1+R, -1+25*R, -1-50*R


def delayed_layers():
    for b in range(3, 64):
        values = witness(b)
        assert sum(values) == 0 and len(set(map(abs, values))) == len(values)
        counts = Counter(valuation(x) for x in subsets(values)[1:-1])
        assert counts == {0: 32, 1: 12, b: 12, b+1: 6}
    print("Delayed odd-layer examples", 61)


def phases_of(S, powers, u):
    phases = []
    for d in powers:
        g, b, c, sign = row(S, d)
        z = sign*c*pow(g*b, -1, 1 << u) % (1 << u)
        phases.append(logarithm(z, u))
    assert sum(phases) % (1 << u) == 0
    return phases


def point_counts(S, powers, brute):
    """Read t from y of a primitive point, without its phase or sign."""
    n = 1+58*S*S
    counts = Counter()
    products = [1]
    for d in powers:
        products += [a*d for a in products]
    for d in products:
        if 1 < d and d*d < n:
            x, y = lift(S, d)
            assert gcd(x, y) == 1
            counts[valuation(y)-1] += 1
    if brute:
        direct = Counter(valuation(y)-1 for x, y in points(S)
                         if y < S and gcd(x, y) == 1)
        assert counts == direct
    return counts


def check_label(u, s, stats, brute=False):
    S = s << u
    n = 1+58*S*S
    powers = [int(p)**int(e) for p, e in fmpz(n).factor()]
    counts = point_counts(S, powers, brute)
    stats["labels"] += 1
    stats["extra points"] += sum(counts.values())
    if len(powers) < 2:
        return
    stats["multiple primes"] += 1
    phases = phases_of(S, powers, u)
    assert all(0 <= t <= u-2 for t in counts)
    for t in range(u-1):
        q = 1 << t
        expected = counts[t] % 2
        category, answer = classify(phases, q)
        stats[category] += 1
        stats["layers"] += 1
        stats["odd"] += expected
        if answer is not None:
            assert answer == expected
            if category == "gap two":
                stats["odd at gap two"] += expected
        if q <= 128:
            assert centered(phases, q) == shortened(phases, q) == expected
            stats["coefficients"] += 1


def labels():
    old = Counter()
    for u in (12, 17, 22, 27):
        for i in range(96):
            check_label(u, 6*i+1, old)
    check_label(39, 1, old)
    assert old["layers"] == 5965 and old["previous zero"] == 523 and old["odd"] == 332
    print("Earlier labels, direct layer counts and decisions", dict(old))
    new = Counter()
    for u in range(7, 12):
        for s in range(1, min(80, 1 << (u-3)), 6):
            check_label(u, s, new, brute=True)
    print("Direct positive-point enumeration", dict(new))


def low_bits():
    for u, i, factors, bits in ((128, 859, (59, 751), 284), (256, 338, (31, 257), 540)):
        assert 0 <= i < i+SIZE//2 < SIZE
        s = FIRST+6*i
        other = s+6*(SIZE//2)
        n = 1+(58*s*s << (2*u))
        m = 1+(58*other*other << (2*u))
        assert valuation(m-n) == bits
        q, rem = divmod(n, 59)
        assert not rem and q > 59 and q % 4 == 3
        assert fmpz(59).is_prime() and fmpz(q).is_prime()
        a, b = factors
        assert fmpz(a).is_prime() and fmpz(b).is_prime()
        assert a != b and m % (a*b) == 0 and m > a*b
        assert gcd(m//(a*b), a*b) == 1
        print("u, s, companion, shared low bits, prime cofactor bits",
              u, s, other, bits, q.bit_length())


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cyclic_cases()
    delayed_layers()
    labels()
    low_bits()
    print("CPU seconds", round(process_time()-start, 4))
