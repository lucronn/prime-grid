"""Forced zero progressions and linear complexity of a complete answer stream."""

from collections import Counter
from functools import reduce
from itertools import combinations, product
from math import gcd
from operator import xor

from flint import arb, ctx

from cubic_orientation import crt
from quadratic_line_cartier import ideal_points
from quadratic_line_proth_fold import K_BITS, X_BITS
from quadratic_line_radius import H
from smooth import row_rank
from structure import primes_through
from theta_decode import Field


INDEX = K_BITS-H-36
SLOPES = 8192


def label(width, wheel, t, i):
    return (width-1)**2-width*(wheel*t*(1+2*i))**2


def packets():
    stats = Counter()
    primes = [p for p in primes_through(127) if p % 8 == 7]
    for p in primes:
        assert [x for x in range(p) if (x*x+8) % p == 0] == []
    for k, wheel in product(range(3, 9), (1, 7)):
        width = 2*4**k
        packet = []
        for t in range(1, 16, 2):
            for p in primes:
                if (width-1)*wheel*t % p == 0:
                    continue
                roots = [i for i in range(p) if label(width, wheel, t, i) % p == 0]
                assert len(roots) == 2
                chosen = []
                for root in roots:
                    lifts = [i for i in range(root, p*p, p)
                             if label(width, wheel, t, i) % (p*p)]
                    assert len(lifts) == p-1
                    chosen.append(lifts[0])
                    stats["root lifts"] += p
                    for i in lifts:
                        norm = label(width, wheel, t, i)
                        if norm > 0:
                            assert not ideal_points(norm)
                            stats["positive forced zeros"] += 1
                assert gcd(chosen[1]-chosen[0], p*p) == 1
                if t == 2*len(packet)+1 and all(entry[0] != p for entry in packet):
                    packet.append((p, t, chosen))
                stats["primes and slopes"] += 1
        for signs in product((0, 1), repeat=len(packet)):
            start, step = 0, 1
            for sign, (p, t, choices) in zip(signs, packet):
                start = crt(start, step, choices[sign], p*p)
                step *= p*p
            for p, t, choices in packet:
                for offset in (-1, 0, 1):
                    assert label(width, wheel, t, start+offset*step) % (p*p) in range(p, p*p, p)
                    stats["joint divisibilities"] += 1
            stats["CRT classes"] += 1
    assert stats["positive forced zeros"]
    print("Zero packets", dict(stats))


def frequency_checks():
    field = Field(4)
    roots = [field.generator(order) for order in (3, 5)]
    stats = Counter()
    for p, root in zip((3, 5), roots):
        for a, b in combinations(range(p), 2):
            for r, s in combinations(range(p), 2):
                assert field.power(root, a*r+b*s) != field.power(root, a*s+b*r)
                stats["two choices"] += 1
    # Exhaust binary words of odd period 15 with two zero classes per coordinate.
    # The Fourier transform lives in GF(16). Phases are independent at odd steps.
    omega = field.generator()
    table = [[field.power(omega, i*j) for i in range(15)] for j in range(15)]
    minimal = 15
    for a, b in product(combinations(range(3), 2), combinations(range(5), 2)):
        free = [i for i in range(15) if i % 3 not in a and i % 5 not in b]
        for mask in range(1, 1 << len(free)):
            support = [k for k, i in enumerate(free) if mask >> k & 1]
            spectrum = [reduce(xor, (row[free[k]] for k in support), 0) for row in table]
            weight = sum(v != 0 for v in spectrum)
            minimal = min(minimal, weight)
            assert weight >= 9
            live = {free[k] for k in support}
            word = [int(i in live) for i in range(15)]
            # Lift to a genuinely even-period sequence by putting zeros on odd phases.
            phase = [x for bit in word for x in (bit, 0)]
            for p, residues in ((3, a), (5, b)):
                assert all(phase[(2*s+p*k) % 30] == 0 for s in residues for k in range(30))
                stats["unscaled failures"] += any(phase[(s+p*k) % 30]
                                                  for s in residues for k in range(30))
            stats["phase streams"] += 1
    # Only the simultaneous pair of tests is now required. This uses the
    # four rows of one tensor product instead of two independent packets.
    free = [i for i in range(15) if i % 3 == 2 or i % 5 >= 2]
    assert len(free) == 11
    for mask in range(1, 1 << len(free)):
        selected = [i for k, i in enumerate(free) if mask >> k & 1]
        spectrum = [reduce(xor, (row[i] for i in selected), 0) for row in table]
        support = [j for j, value in enumerate(spectrum) if value]
        assert max(len({j % p for j in support}) for p in (3, 5)) >= 3
        stats["joint packet streams"] += 1
    # A repeated copy of the period-three test cannot force 3^2 frequencies.
    assert sum(field.power(roots[0], i) != 0 for i in range(3)) == 3
    assert all(reduce(xor, (field.power(roots[0], i*j) for i in range(3)), 0)
               == int(j % 3 == 0) for j in range(9))
    assert [gcd(i, 15) == 1 for i in range(15)] == [i % 3 != 0 and i % 5 != 0 for i in range(15)]
    print("Two-root fibers", dict(stats), "minimum support", minimal)


def binary_streams():
    stats = Counter()
    # Every binary recurrence of order at most five. Test a stride both before
    # and after extending a finite string of zeros by its recurrence.
    for d in range(1, 6):
        for state, rule in product(range(1 << d), repeat=2):
            terms = [(state >> j) & 1 for j in range(d)]
            window = state
            for _ in range(140):
                bit = (window & rule).bit_count() % 2
                terms.append(bit)
                window = (window >> 1) | (bit << (d-1))
            for step in (3, 5, 7):
                for a in range(step):
                    section = terms[d+a::step]
                    if not any(section[:d]):
                        assert not any(section)
                        stats["continued zeros"] += 1
            if any(terms[:d]) and not any(terms[d:]):
                stats["transients"] += 1
            stats["recurrences"] += 1
    for bits in product(range(2), repeat=11):
        cols = [sum(bits[i+j] << i for i in range(6)) for j in range(6)]
        rank = row_rank(cols)
        if rank == 6:
            continue
        for size in range(rank+1):
            if row_rank(cols[:size+1]) != size+1:
                break
        assert size <= rank
        masks = [mask for mask in range(1 << size)
                 if reduce(xor, (cols[j] for j in range(size) if mask >> j & 1), 0) == cols[size]]
        assert len(masks) == 1
        stats["singular Hankel"] += 1
    assert stats["transients"]
    print("Recurrence controls", dict(stats))


def budget():
    lo, hi = 30, 33
    lower = (2**hi-2**lo)/4-arb("2.072")*((arb(2)**hi).sqrt()+(arb(2)**lo).sqrt())
    pool = lower/(hi*arb(2).log())-(X_BITS+INDEX)/arb(lo)
    assert pool > 73_000_000
    count = 54_000_000
    assert (count-SLOPES+1)*arb(3).log() > INDEX*arb(2).log()
    assert 2*count/2**lo < .101
    step_bits = 2*hi*SLOPES
    assert step_bits == 540_672
    assert INDEX-step_bits-1 == 81_752_049
    assert INDEX-step_bits-2 == 81_752_048
    assert SLOPES < 2**lo and 8*320*10**9*365*86400 < 2**67
    print("Prime supply, step bits, full and Hankel order exponents",
          pool.str(14), step_bits, INDEX-step_bits-1, INDEX-step_bits-2)


if __name__ == "__main__":
    ctx.threads = 1
    packets()
    frequency_checks()
    binary_streams()
    with ctx.workprec(128):
        budget()
