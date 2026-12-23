"""Quintic reciprocity sieve for factors 10p+1 of Mersenne numbers."""

from collections import defaultdict
from hashlib import sha256
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_sieve import (
    BLOCK, FIRST, LENGTH, STOP, by_power, previous, prime_slice, progressions,
)
from principal_window import prime_table

Q_MIN = 10*FIRST + 1
Q_MAX = 10*STOP + 1
# With p and 10p+1 prime, p is 1 modulo 6 in this interval.
START = FIRST + (1-FIRST) % 6
Q_START = 10*START + 1
SLOTS = (STOP-START)//6 + 1
OLD_SHA = "7b276ebba42bf3f31abeeee211189445fd9ee4d02b773c8545b02264536d00c2"


def prime_pairs():
    """The q progression extends past the old square-root sieve limit."""
    flags = np.ones(SLOTS, dtype=np.bool_)
    for r in prime_table(isqrt(Q_MAX)):
        if 6 % r:
            flags[-START*pow(6, -1, r) % r::r] = False
        if 60 % r:
            flags[-Q_START*pow(60, -1, r) % r::r] = False
    return flags


def real_parts(top):
    """All (x²+5y²)/2 and xy, sorted by the first of the two."""
    rows = []
    xmax = isqrt(2*top)
    for x in range(-xmax, xmax+1):
        if x % 5 not in (1, 3):
            continue
        ymax = isqrt((2*top-x*x)//5)
        y = np.arange(-ymax+(x+ymax) % 2, ymax+1, 2, dtype=np.int64)
        rows.append(np.column_stack(((x*x+5*y*y)//2, x*y)))
    table = np.concatenate(rows)
    return table[np.argsort(table[:, 0])].T.copy()


def imaginary_parts(top):
    """The fixed sector c>0, d>=0 selects one of the four conjugates."""
    groups = defaultdict(list)
    for c in range(1, isqrt(top//5)+1):
        for d in range(2*c % 5, isqrt(top//5-c*c)+1, 5):
            offset = 5*(c*c+d*d)
            cross = c*c + 4*c*d - d*d
            groups[offset % 48, cross % 48].append((offset, cross))
    return groups


def quintic(pairs):
    """Return prime-pair hits once each, without any modular powers of two."""
    bottom = isqrt(4*Q_MIN-1) + 1
    top = isqrt(5*Q_MAX)
    real, product = real_parts(top)
    groups = imaginary_parts(top)
    trials = norms = 0
    matches = []
    for (r, s), shifts in groups.items():
        # q = 23 mod 24, and 4q depends only on T and D modulo 48 here.
        possible = ((real+r)**2 - 5*(s-product)**2) % 96 == 92
        base, mixed = real[possible], product[possible]
        for offset, cross in shifts:
            lo, hi = np.searchsorted(base, [bottom-offset, top-offset+1])
            trace = base[lo:hi]+offset
            diff = cross-mixed[lo:hi]
            q = (trace*trace - 5*diff*diff)//4
            trials += len(q)
            keep = (trace > 5*np.abs(diff)) & (q >= Q_MIN) & (q <= Q_MAX)
            q = q[keep]
            norms += len(q)
            assert np.all((q-Q_START) % 60 == 0)
            indices = (q-Q_START)//60
            matches.append(indices[pairs[indices]])
    indices = np.sort(np.concatenate(matches))
    assert np.all(np.diff(indices) > 0)
    print("Real pairs, imaginary pairs, norm evaluations, in range",
          len(real), sum(map(len, groups.values())), trials, norms)
    return START+6*indices


def centered_power(p):
    """Direct test with centered representatives before each modular square."""
    q = 10*p+1
    assert (Q_MAX//2)**2 < 2**63 and STOP < 2**29
    state = np.ones_like(q)
    for j in reversed(range(29)):
        small = np.minimum(state, q-state)
        state = small*small % q
        state <<= (p >> j) & 1
        state -= q*(state >= q)
    return state == 1


def compare_previous(matches):
    """Rebuild the earlier set, verify its digest and update it in blocks."""
    archive = np.array(previous(), dtype=np.int64)
    assert not any(pow(2, p, 10*p+1) == 1 for p in map(int, archive))
    steps = {b: progressions(b) for b in (0, 1, 3, 4)}
    raw = earlier = joint = prior_reports = removed = 0
    before, after = sha256(), sha256()
    remaining = bits = 0
    examples = []
    for first in range(0, LENGTH, BLOCK):
        size = min(BLOCK, LENGTH-first)
        local = np.flatnonzero(prime_slice(steps[0], first, size))
        p = FIRST+2*(local+first)
        raw += len(p)
        excluded = np.zeros(len(p), dtype=np.bool_)
        for b in (1, 3, 4):
            positions = np.flatnonzero(prime_slice(steps[b], first, size)[local])
            excluded[positions] |= by_power(p[positions].astype(np.uint64), b)
        reports = np.isin(p, archive, assume_unique=True)
        lo, hi = np.searchsorted(matches, [p[0], p[-1]+1])
        found = np.isin(p, matches[lo:hi], assume_unique=True)
        assert int(found.sum()) == hi-lo
        earlier += int(excluded.sum())
        joint += int((found & excluded).sum())
        prior_reports += int((found & reports).sum())
        old = ~(reports | excluded)
        before.update(p[old].astype("<u4").tobytes())
        new = old & ~found
        removed += int((old & found).sum())
        if len(examples) < 3:
            examples.extend(map(int, p[old & found][:3-len(examples)]))
        left = p[new]
        remaining += len(left)
        bits += int(left.sum())
        after.update(left.astype("<u4").tobytes())
    assert before.hexdigest() == OLD_SHA
    assert after.hexdigest() == "d59eea1dbcf23181080fb1a6bba1e358373a389a4bd13d57af4a9b0ff68c0279"
    print("Raw prime p, earlier factor exclusions, reports", raw, earlier, len(archive))
    print("Overlaps with earlier factors and reports, new exclusions", joint, prior_reports, removed)
    print("Before, after, sum of remaining exponents", remaining+removed, remaining, bits)
    print("New examples", [(p, 10*p+1) for p in examples])
    print("Remaining SHA-256", after.hexdigest())


def run():
    start = process_time()
    flags = prime_pairs()
    p = START+6*np.flatnonzero(flags)
    setup = process_time()
    result = quintic(flags)
    forms = process_time()
    direct = p[centered_power(p)]
    power = process_time()
    assert np.array_equal(result, direct)
    # Independent arbitrary-precision powering includes q above 2^32.
    check = np.fromiter((pow(2, int(e), 10*int(e)+1) == 1 for e in p),
                        dtype=np.bool_, count=len(p))
    assert np.array_equal(result, p[check])
    assert np.all(result % 12 == 7)
    replay = process_time()
    assert all(fmpz(e).is_prime() and fmpz(10*e+1).is_prime() for e in map(int, p))
    pair_check = process_time()
    print("Prime pairs, p=3 mod 4, factors, factors above 2^32",
          len(p), int((p % 4 == 3).sum()), len(result), int((10*result+1 > 2**32).sum()))
    print("Matches SHA-256", sha256(result.astype("<u4").tobytes()).hexdigest())
    print("CPU s for pair sieve, norms, centered powers, Python powers, FLINT primes",
          *(round(t, 4) for t in (setup-start, forms-setup, power-forms,
                                  replay-power, pair_check-replay)))
    del flags, p, check
    compare_previous(result)
    stop = process_time()
    print("Earlier sieve replay and total CPU s", round(stop-pair_check, 4), round(stop-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the arithmetic checks")
    run()
