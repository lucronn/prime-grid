"""Check power-prefix sign support, cyclic rank and the compressed zero gate."""

from collections import Counter
from itertools import permutations
from math import gcd, isqrt, log
from random import Random
import sys
from time import process_time_ns

from character import jacobi
from structure import primes_through, strong_prime_check


WHEEL = (3, 5, 7, 11, 13, 17)
PRIMES = primes_through(2**15)


def prime(n):
    limit = isqrt(n)
    for p in PRIMES:
        if p > limit:
            return True
        if n % p == 0:
            return False
    assert limit <= 2**15
    return True


def legendre_bit(value, p):
    sign = pow(value, (p-1)//2, p)
    assert sign in (1, p-1) and jacobi(value, p) == (1 if sign == 1 else -1)
    return int(sign == p-1)


def progression(s):
    signs = Counter()
    for k in range(1, 65536, 2):
        p = (k << s)+1
        if p % 3 != 2 or not prime(p):
            continue
        x = pow(3, k, p)
        assert pow(x, 2**(s-1), p) == p-1
        row = []
        for _ in range(2):
            row.extend(legendre_bit(v, p) for v in (1-x, 2-x, 2+x))
            x = x*x % p
        row.append(legendre_bit(1-x, p))
        signs[tuple(row)] += 1
    print("Progression", s, signs.total(), len(signs), min(signs.values()), max(signs.values()))
    assert len(signs) == 128


def rows(s):
    for k in range(2**(s-1)+1, 2**s, 2):
        n = (k << s)+1
        if all(n % p for p in WHEEL):
            yield k, n


def parameter(n):
    for base in range(2, n-1):
        symbol = jacobi(base, n)
        if symbol == 0:
            return None
        if symbol < 0:
            return base
    raise AssertionError("missing initial decision")


def initial(k, n):
    base = parameter(n)
    return None if base is None else (base, pow(base, k, n))


def valuation(bits, width):
    """(1+T)-adic order of a packed binary polynomial modulo 1+T^width."""
    degree = 0
    while width > 1:
        width //= 2
        upper = bits >> width
        remainder = upper ^ (bits & ((1 << width)-1))
        if remainder:
            bits = remainder
        else:
            degree += width
            bits = upper
    return degree+int(bits == 0)


def binary_rank(columns):
    pivots = {}
    for col in columns:
        while col:
            head = col.bit_length()
            if head not in pivots:
                pivots[head] = col
                break
            col ^= pivots[head]
    return len(pivots)


def orientations(p, x, s, terminal):
    """Compute each orbit once and compare with successive norm projections."""
    width = 2**(s-2)
    all_ones = (1 << (2*width))-1
    columns = []
    current = x
    for j in range(s-1):
        period = width >> j
        row = 0
        z = current
        for i in range(period):
            row |= legendre_bit(1-z, p) << i
            z = pow(z, 5, p)
        assert z == current
        if j:
            assert row == (previous ^ (previous >> period)) & ((1 << period)-1)
        else:
            order = valuation(row, width)
        previous = row
        positive = row*((1 << width)-1)//((1 << period)-1)
        negative = positive if j else positive ^ ((1 << width)-1)
        columns.append(positive | (negative << width))
        assert legendre_bit(1-pow(current, -1, p), p) == (negative & 1)
        current = current*current % p
    assert current == p-1 and previous == terminal
    assert (order == 0) == bool(terminal)
    predicted = 1+sum((width >> j) > order+1 for j in range(1, s-2))
    observed = binary_rank([all_ones, *columns])-1
    assert predicted == observed
    if terminal:
        assert observed == s-2
    length = min(4, s-2)
    patterns = {tuple((col >> i) & 1 for col in columns[:length])
                for i in range(2*width)}
    print("Orbit", s, p, "terminal bit, valuation, affine rank, patterns",
          terminal, order, observed, len(patterns))


def check_orbits(s):
    covered = set()
    for k, n in rows(s):
        if not prime(n):
            continue
        _, x = initial(k, n)
        terminal = legendre_bit(1-pow(x, 2**(s-2), n), n)
        if terminal not in covered:
            orientations(n, x, s, terminal)
            covered.add(terminal)
        if len(covered) == 2:
            break
    return len(covered)


def campaign(interval, gate):
    counts = Counter()
    proved = []
    start = process_time_ns()
    for s in interval:
        for k, n in rows(s):
            counts["survivors"] += 1
            seed = initial(k, n)
            if seed is None:
                counts["seed exit"] += 1
                continue
            base, x = seed
            counts["products"] += k.bit_length()+k.bit_count()-2
            depth = s//2
            for _ in range(depth):
                x = x*x % n
            counts["products"] += depth
            if gate and gcd(1-x, n) != 1:
                counts["early"] += 1
                continue
            for _ in range(s-1-depth):
                x = x*x % n
            counts["products"] += s-1-depth
            if x == n-1:
                assert pow(base, k << (s-1), n) == n-1
                proved.append(n)
                counts["replays"] += 1
    counts["ns"] = process_time_ns()-start
    return counts, proved


def controls(interval):
    labels = []
    zeros = probes = 0
    for s in interval:
        for k, n in rows(s):
            if prime(n):
                labels.append(n)
            seed = initial(k, n)
            if seed is None:
                continue
            _, x = seed
            hit = False
            for _ in range(s//2):
                left, right = jacobi(1-x, n), jacobi(1+x, n)
                x = x*x % n
                assert left*right == jacobi(1-x, n)
                probes += 1
                hit |= left*right == 0
            assert hit == (gcd(1-x, n) != 1)
            zeros += hit
    return labels, zeros, probes


def panel():
    rng = Random(20261221053)
    for s in range(16, 21):
        for index in rng.sample(range(2**(s-2)), 2048):
            k = 2**(s-1)+1+2*index
            yield s, k, (k << s)+1


def transfer(bound, mode):
    counts = Counter()
    exits = Counter()
    proved = []
    start = process_time_ns()
    wheel = primes_through(bound)[1:]
    for s, k, n in panel():
        if any(n % p == 0 for p in wheel):
            continue
        counts["survivors"] += 1
        base = parameter(n)
        if base is None:
            counts["seed exit"] += 1
            continue
        counts["products"] += k.bit_length()+k.bit_count()-2+s-1
        if mode == "full":
            x = pow(base, k << (s-1), n)
        else:
            t = 4 if mode == "four" else s//2
            x = pow(base, k << t, n)
            if gcd(1-x, n) != 1:
                exits[s] += 1
                counts["products"] -= s-1-t
                continue
            x = pow(x, 1 << (s-1-t), n)
        if x == n-1:
            y = pow(base, k, n)
            for _ in range(s-1):
                y = y*y % n
            assert y == n-1
            proved.append(n)
    return counts, exits, proved, process_time_ns()-start


def incidence_interval(count):
    """Two Chernoff endpoints for each of nine sampled rates, family risk .05."""
    size = 5*2048
    observed = count/size
    assert 0 < observed < 1
    limits = []
    for outside in (0., 1.):
        inside = observed
        for _ in range(48):
            q = (outside+inside)/2
            loss = count*log(observed/q)+(size-count)*log((1-observed)/(1-q))
            if loss <= log(360):
                inside = q
            else:
                outside = q
        limits.append(outside)
    return limits


def followup():
    labels = [n for s, k, n in panel() if strong_prime_check(n)]
    print("Transfer labels", len(labels))
    arms = ("full", "four", "half")
    for bound in (17, 97, 1009):
        times = Counter()
        census = {}
        for order in permutations(arms):
            for mode in order:
                counts, exits, proved, ns = transfer(bound, mode)
                assert proved == labels
                assert census.setdefault(mode, (counts, exits)) == (counts, exits)
                times[mode] += ns
        for mode in arms:
            counts, exits = census[mode]
            print(bound, mode, dict(counts), "early", exits.total(),
                  [exits[s] for s in range(16, 21)], "ms", times[mode]/1e6)
            if mode != "full":
                low, high = incidence_interval(counts["survivors"])
                first, last = incidence_interval(exits.total())
                print("95% simultaneous, eligible-row exit rate", first/high, last/low)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    if sys.argv[1:] == ["--transfer"]:
        followup()
        sys.exit()
    for s in (5, 6):
        progression(s)
    print("Orbit count", sum(check_orbits(s) for s in range(5, 16)))
    for interval in (range(5, 10), range(10, 16)):
        labels, zeros, probes = controls(interval)
        print("Control", interval, len(labels), zeros, probes)
        for gate in (False, True, True, False):
            counts, proved = campaign(interval, gate)
            assert proved == labels and counts["early"] == gate*zeros
            print(interval, "gate" if gate else "full", dict(counts))
