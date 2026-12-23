"""Check shared cyclic guards, lift endpoints and binary single-coefficient reads."""

from collections import Counter
from fractions import Fraction as F
from functools import cache, reduce
from itertools import permutations
from math import isqrt, prod
from operator import xor

import numpy as np

from prime_norm_prefix import H
from primitive import multiply
from structure import primes_through


N = 2**22-1
B = 249_944
K = H//2
SCALE = 2**50


def inert_primes():
    """Sieve only 6a+5, starting each strike no earlier than the prime square."""
    limit = 2**25
    flags = np.ones((limit+1)//6, dtype=bool)
    for p in primes_through(isqrt(limit))[2:]:
        first = p*p//6  # ceil((p²-5)/6), since p² is one modulo six
        start = first+(-5*pow(6, -1, p)-first) % p
        flags[start::p] = False
    return 6*np.flatnonzero(flags).astype(np.int32)+5


def common_limits(primes):
    assert list(primes[:30]) == [p for p in primes_through(400) if p % 6 == 5][:30]
    count = len(primes)
    at22, at23 = np.searchsorted(primes, [2**22, 2**23])
    assert count-at23 == 749_831 and at23-at22 == 134_151
    assert primes[at23] > 2*(N+2) and primes[at22] > N+2
    assert 3*B-2 <= count-at23
    assert (count-at22+2)//3 == 294_661
    v = H-50*(3*B-2)-48
    assert F(1, 32)-F(B-1, 24*N) > F(B*(B-1), 2**42)
    assert 10 < 2**4 and v+50*(3*B-2)+4 == H-44
    assert 24*(B-1) > 2**22 and 64*B < 2**24
    assert 320*10**9*8*366*86400 < 2**67
    print("inert primes, two-row, extra one-row", count, count-at23, at23-at22)
    print("binary exponent, odd bits at most, dense write years log2 above", v, H-v-22, H-24-67)

    # Strike five and eleven first, bounding each residue count by a full-period estimate.
    tail = primes[2:].astype(np.int64)
    upper = F(int(((SCALE+tail-1)//tail).sum()), SCALE)
    length = 80_000_000
    remaining = F(40*length, 55)*(1-upper)-4*(count-1)
    assert upper < F(".92032938") and remaining-87*3 > 500_000
    # Divisor-count exception at tau(Delta) >= 2^88.
    assert 2*(2+F(K+458, 2)*F(".69315")) < 2**27
    print("tail reciprocal upper, uncovered lower", float(upper), int(remaining-87*3))


def missing_offsets(turns, small, include_five, cut):
    # Index zero represents h=1-turns. The last index represents h=2*turns.
    left = 1-turns
    flags = np.ones(3*turns, dtype=bool)
    flags[-left] = False
    cost = 0
    for prime in small:
        p = int(prime)
        root = 1
        if p == 5:
            if not include_five:
                continue
            root = -2*pow(24*pow(2, H-cut, p), -1, p) % p
        start = (root-left) % p
        hole = (root-left) % (p*p)
        old = flags[hole::p*p].copy()
        flags[start::p] = False
        flags[hole::p*p] = old
        cost += p.bit_length()
    return int(flags.sum()), cost


def calendar(extra):
    ell = 48_574_621+extra+extra % 2
    distance = 3*(K-ell)-H-24
    seconds = []
    for ms in (1, 0):
        path = (3*K+ell-4)*F(".0066899224")+(4*K+2*ell-5)*F(ms, 1000)
        free = 290*86400-10800-60-F(2*N, 1000)-4-2*path
        seconds.append(round(float(free), 2))
    print("extra, ell, distance log, free seconds", extra, ell, distance, *seconds)
    return distance >= 60


def dyadic_limits(primes):
    small = primes[:np.searchsorted(primes, 2**17)]
    assert len(small)-1 == 6144
    for cut in (21, 22, 23):
        turns = 87_040 << (cut-21)
        size = F(24, 2**cut)
        assert size*turns == F(255, 256)
        assert F(1, 2**26)+F(1, 2**66) < F(255, 256*N)
        assert F(1, 2**25)+F(1, 2**65) < size
        if cut == 21:
            assert 3*turns-1 == 261_119
            assert np.count_nonzero((primes > 2**18) & (primes < 2**24)) >= 3*turns-1
            assert calendar(24*(3*turns-1))
        for five in (False, True):
            missing, small_bits = missing_offsets(turns, small, five, cut)
            first = np.searchsorted(primes, 2*turns, side="right")
            assigned = primes[first:first+missing]
            assert len(assigned) == missing
            bits = small_bits+sum(int(np.count_nonzero(assigned >= 2**j)) for j in range(25))
            if cut == 21 and not five:
                assert (missing, small_bits) == (97_518, 97_298)
            print("cut, five, missing, small bits, last prime", cut, five, missing, small_bits, assigned[-1])
            fits = calendar(bits)
            if cut <= 22:
                assert fits


def paired_cover(primes):
    """Fold offsets separated by a common prime into one lifted guard."""
    turns = 348_160
    left, stop = 1-turns, 2*turns+1
    length = stop-left
    live = bytearray([1])*length
    live[-left] = 0
    assigned = []
    for prime in primes[:np.searchsorted(primes, 2**19)]:
        p = int(prime)
        root = 11 if p == 5 else 172_096
        assert root % p
        assigned.append((p, root))
        for pos in range((root-left) % p, length, p):
            if (pos+left-root) % (p*p):
                live[pos] = 0
    assert sum(live) == 296_043
    probes = pairs = 0
    for prime in primes[np.searchsorted(primes, 2**19):np.searchsorted(primes, 2**20)]:
        p = int(prime)
        size = min(-left, length-p)
        if size <= 0:
            break
        origin = 2_654_435_761*p % size
        for j in range(512):
            probes += 1
            pos = (origin+j) % size
            if live[pos] and live[pos+p]:
                live[pos] = live[pos+p] = 0
                assigned.append((p, pos+left-p))
                pairs += 1
                break
    singles = sum(live)
    assert (pairs, singles) == (18_945, 258_153)
    remaining = np.flatnonzero(np.frombuffer(live, dtype=np.uint8))+left
    first = np.searchsorted(primes, 2**20)
    large = primes[first:first+singles]
    assert len(large) == singles and large[0] > max(-left, stop-1)
    # Independent coverage using slices at p and p², including the selected lifts.
    uncovered = np.ones(length, dtype=bool)
    for p, root in assigned:
        assert root % p
        if p == 5:
            assert -root*24*pow(2, H-23, p) % p == 2
        offset = (root-left) % (p*p)
        original = uncovered[offset::p*p].copy()
        uncovered[(root-left) % p::p] = False
        uncovered[offset::p*p] = original
    assert uncovered[-left] and np.array_equal(np.flatnonzero(uncovered)+left, np.sort(np.append(remaining, 0)))
    assert np.all(remaining % large != 0)
    small_bits = sum(p.bit_length() for p, _ in assigned)
    cost = small_bits+sum(int(np.count_nonzero(large >= 2**j)) for j in range(25))
    print("paired cover, probes, pairs, singles, last prime", probes, pairs, singles, large[-1])
    assert calendar(cost)


def lift(p, slope, starts, width):
    """Avoid two complete sets of forbidden residues for t in t+starts+i*slope."""
    if slope % p == 0:
        return next(t for t in range(3) if all((t+a) % p for a in starts))
    inverse = pow(slope, -1, p)
    left = [(-a*inverse-width+1) % p for a in starts]
    for begin in left:
        point = (begin+width) % p
        if all((point-pos) % p >= width for pos in left):
            return point*slope % p
    raise AssertionError("two short cyclic intervals unexpectedly cover the circle")


def check_lifts():
    counts = Counter()
    for p in (5, 11, 17):
        for width in range(1, (p+1)//2):
            for slope in range(p):
                for a in range(p):
                    for b in range(p):
                        t = lift(p, slope, (a, b), width)
                        assert all((t+start+i*slope) % p for start in (a, b) for i in range(width))
                        counts["flat" if not slope else "unit"] += 1
    print("lift controls", dict(counts))


@cache
def norm_count(index):
    """Count positive solutions directly, including the zero convention on negative indices."""
    if index < 0:
        return 0
    label = 24*index+7
    hits = 0
    for x in range(1, isqrt(label//4)+1, 2):
        y2, rem = divmod(label-4*x*x, 3)
        hits += not rem and y2 > 0 and isqrt(y2)**2 == y2
    return hits


@cache
def unary(limit):
    bound = isqrt(limit//6)+2
    j = np.arange(-bound, bound+1, dtype=np.int64)
    u = 2*j*(3*j-1)
    t = np.arange(isqrt(2*limit)+1, dtype=np.int64)
    v = t*(t+1)//2
    return u[u <= limit], v[v <= limit]


def cyclic_counts(top, addresses, modulus):
    """Sparse clipped product at the requested addresses by exact triangular membership."""
    u, _ = unary(top)
    result = []
    for e in addresses:
        count = 0
        for target in range(e % modulus, 2*top+1, modulus):
            tail = target-u
            discriminant = 8*tail[(tail >= 0) & (tail <= top)]+1
            roots = np.sqrt(discriminant).astype(np.int64)
            count += int(np.count_nonzero(roots*roots == discriminant))
        result.append(count)
    return result


def panels():
    primes = (11, 17, 23, 29)
    wheel = prod(primes)
    starts = [(wheel-1)//4+(3+4*j)*wheel for j in range(2)]
    for factor in range(8, 65, 4):
        gap = factor*wheel
        top = starts[1]+2*gap
        for order in permutations(primes):
            guards = list(zip((-1, 1, 2, 3), order))
            residue = sum(-pow(24*h*(wheel//p), -1, p)*(wheel//p) for h, p in guards) % wheel
            for modulus in range(residue, top, wheel):
                if modulus <= top//2 or modulus % 2 or not modulus % 5:
                    continue
                assert all((1+24*h*modulus) % p == 0 for h, p in guards)
                bad = {i for i in range(-2, 3) for start in starts for h, p in guards
                       if (24*(start+i*gap+h*modulus)+7) % (p*p) == 0}
                yield top, starts, gap, modulus, bad


def miniature():
    tested = Counter()
    errors = {key: Counter() for key in ("correct", "negative", "short", "square", "perturbed")}
    for top, starts, gap, modulus, bad in panels():
        full_interval = 2*modulus > top+gap
        accept = {"correct": full_interval and not bad,
                  "negative": full_interval and not any(i >= 0 for i in bad),
                  "short": not full_interval and not bad,
                  "square": full_interval, "perturbed": full_interval and not bad}
        for key, valid in accept.items():
            if not valid or tested[key] >= 80:
                continue
            tested[key] += 1
            for start in starts:
                slots = [start+i*gap for i in range(2, -3, -1)]
                expected = [norm_count(e) for e in slots]
                actual = cyclic_counts(top, slots, modulus+2*(key == "perturbed"))
                for j in range(4):
                    # L=1+T at order five, so two adjacent ages give one lag.
                    if (expected[j]+expected[j+1]-actual[j]-actual[j+1]) % 2:
                        errors[key][j] += 1
                if key == "correct":
                    assert actual == expected
        if min(tested.values(), default=0) == 80 and len(tested) == len(errors):
            break
    assert all(tested[k] == 80 and bool(errors[k]) == (k != "correct") for k in errors)
    print("80 panels per control, wrong lags", {k: dict(v) for k, v in errors.items()})


def taylor(exponent, modulus):
    value = 1
    for j in range(modulus.bit_length()-1):
        if exponent & (1 << j):
            value ^= value << (1 << j)
    return value


def dyadic_toy():
    counts = Counter()
    for modulus in (256, 512, 1024):
        root = ((5-7)*pow(24, -1, 25)-modulus) % 25
        for gap in range(50, modulus//2, 25):
            anchors = list(range(root, gap, 25))
            top = anchors[-1]+2*gap
            if top >= modulus or 2*top-anchors[0]+2*gap >= 2*modulus:
                continue
            u, v = unary(top)
            a, b = (reduce(xor, (taylor(int(j), modulus) for j in terms)) for terms in (u, v))
            polynomial = multiply(multiply(a, b), 1 ^ taylor(gap, modulus))
            for start in anchors:
                assert (24*(start+modulus)+7) % 25 == 5
                slots = [start+i*gap for i in range(2, -3, -1)]
                direct = [norm_count(e) for e in slots]
                wrong = cyclic_counts(top, slots, modulus+1)
                for j, e in enumerate(slots[:4]):
                    want = (direct[j]+direct[j+1]) % 2
                    shift = taylor(modulus-1-e, modulus)
                    assert (multiply(polynomial, shift) >> (modulus-1)) & 1 == want
                    counts["lags"] += 1
                    counts["perturbed"] += (wrong[j]+wrong[j+1]) % 2 != want
                    if gap % 4 == 0 and start % 4 == 1:
                        small = modulus//4
                        left = reduce(xor, (taylor(int(x)//4, small) for x in u))
                        right = reduce(xor, (taylor(int(x)//4, small) for x in v if x % 4 == 1))
                        weighted = multiply(multiply(left, right), 1 ^ taylor(gap//4, small))
                        reduced = multiply(weighted, taylor(small-1-e//4, small))
                        assert (reduced >> (small-1)) & 1 == want
                        counts["normalized"] += 1
    assert counts["lags"] > counts["perturbed"] > 0
    assert counts["normalized"]
    print("dyadic Hasse", dict(counts))


if __name__ == "__main__":
    check_lifts()
    miniature()
    dyadic_toy()
    inert = inert_primes()
    common_limits(inert)
    dyadic_limits(inert)
    paired_cover(inert)
