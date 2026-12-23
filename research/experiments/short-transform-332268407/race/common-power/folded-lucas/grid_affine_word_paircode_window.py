"""Test whether the small output modulus also suffices before the prime-product gcd."""
from bisect import bisect_right
from math import comb, gcd, log2, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_affine_word_paircode import (
    BITS, D, K, P, SEED, DEPTH, Locator, common, divisors, make_pairs, multiplier,
    price, production, screen,
)


PREFIX = 8192
PATTERN = (0, 1, 2, 4, 5, 6)


def moment_product(live, locator):
    """Evaluate the candidate product modulo p^3 from its first two index moments."""
    p = locator.p
    count = int(live.sum())
    total = squares = 0
    for start in range(0, len(live), 1 << 15):
        indices = np.flatnonzero(live[start:start+(1 << 15)]).astype(np.int64)+start
        total += int(indices.sum())
        # A block sum is below 2^(15+2*24), so signed 64-bit products suffice.
        squares += int(indices @ indices)
    c = 1+locator.base
    increment = locator.ratio-1
    slope = locator.base * pow(c, -1, p**3) % (p**3)
    second = slope*((squares-total)//2) + slope*slope*((total*total-squares)//2)
    value = 1+slope*increment*total+second*increment**2
    return pow(c, count, p**3)*value % (p**3)


def connected_prefix(live):
    """Identify equal-status components forced by the six translated positions."""
    parent = list(range(PREFIX))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    steps = 0
    for d in range(1, PREFIX//6+1):
        valid = live[:PREFIX-6*d].copy()
        for shift in PATTERN[1:]:
            valid &= live[shift*d:PREFIX-(6-shift)*d]
        for start in np.flatnonzero(valid).tolist():
            base = root(start)
            for shift in PATTERN[1:]:
                parent[root(start+shift*d)] = base
        steps = d
        if d % 32 == 0 and len({root(i) for i in np.flatnonzero(live[:PREFIX]).tolist()}) == 1:
            break
    assert len({root(i) for i in np.flatnonzero(live[:PREFIX]).tolist()}) == 1
    print("Connected prefix size, live, last step", PREFIX, int(live[:PREFIX].sum()), steps)


def extension(live):
    """For every later survivor find a six-position relation with five earlier ones."""
    width = 1 << 16
    data = np.packbits(live, bitorder="little").tobytes()
    record = 0
    for start in range(PREFIX, len(live), width):
        window = int.from_bytes(data[(start-PREFIX)//8:(start+width)//8], "little")
        missing = window >> PREFIX
        for d in range(1, PREFIX//6+1):
            # End at the current index. All five lower positions must be live.
            possible = missing & (window >> (PREFIX-d))
            for offset in (2, 4, 5, 6):
                possible &= window >> (PREFIX-offset*d)
                if not possible:
                    break
            missing ^= possible
            if not missing:
                record = max(record, d)
                break
        assert not missing, (start, missing.bit_count())
    return record


def next_divisors(pairs, live):
    """Collect a supply of known composites among the 36-bit survivors."""
    q = (1 << DEPTH)+1
    primes = []
    while len(primes) < 512:
        if fmpz(q).is_prime():
            primes.append(q)
        q += 2*D
    first = divisors(pairs, primes)
    proven = np.flatnonzero(live & (first != 0)).tolist()
    for i in proven:
        q = primes[int(first[i])-1]
        assert pow(multiplier(pairs, i) << K, D, q) == q-1
    print("Further eligible primes, first, last, additional exclusions, left",
          len(primes), primes[0], primes[-1], len(proven), int(live.sum())-len(proven))
    assert (len(proven), primes[-1]) == (7955, 70_351_323_137)
    return proven, primes[-1]


def sum_choices(pool):
    """Pick disjoint pairs whose differences cover every possible index by addition."""
    slots = []
    covered = 0
    while covered < (1 << BITS)-1:
        ordered = sorted(pool)
        best = 0
        for a in ordered:
            b = ordered[bisect_right(ordered, a+covered+1)-1]
            if b-a > best:
                best = b-a
                choice = a, b
                if best == covered+1:
                    break
        assert 0 < best <= covered+1
        slots.append(choice)
        pool.difference_update(choice)
        covered += best
    print("Index-sum slots and coverage", len(slots), covered)
    return slots


def square_choices(pool):
    """Equal gaps yield equal-sum alternative pairs. Certify full square coverage."""
    ordered = iter(sorted(pool))
    gaps = {}
    slots = []
    reached = 1
    mask = (1 << P)-1
    for c, d in zip(ordered, ordered):
        gap = d-c
        if gap not in gaps:
            gaps[gap] = (c, d)
            continue
        a, b = gaps.pop(gap)
        assert a+d == b+c
        weight = (b*b+c*c-a*a-d*d) % P
        slots.append(((a,d), (b,c), weight))
        reached |= ((reached << weight) & mask) | (reached >> (P-weight))
        if reached == mask:
            print("Equal-sum slots and square coverage", len(slots), reached.bit_count())
            return slots
    raise AssertionError("Insufficient square coverage")


def fill_sum(slots, index):
    target = (1 << BITS)-1-index
    result = [index]
    for a, b in reversed(slots):
        if b-a <= target:
            result.append(b)
            target -= b-a
        else:
            result.append(a)
    assert target == 0
    return result


def example(square_slots, difference):
    """Exhibit one filling by splitting the short list into two halves."""
    def sums(slots):
        values = [0]
        for _, _, weight in slots:
            values += [(v+weight) % P for v in values]
        return values

    middle = len(square_slots)//2
    lower = {v: i for i, v in enumerate(sums(square_slots[:middle]))}
    for j, v in enumerate(sums(square_slots[middle:])):
        i = lower.get((difference-v) % P)
        if i is not None:
            bits = i+(j << middle)
            return [entry for position, slot in enumerate(square_slots)
                    for entry in slot[(bits >> position) & 1]]
    raise AssertionError("Unexpected missing square sum")


def padding(proven, live, pairs):
    anchors = set(proven)
    pool = anchors.copy()
    pivot = min(pool)
    pool.remove(pivot)
    slots = sum_choices(pool)
    squares = square_choices(pool)
    used = [pivot] + [i for pair in slots for i in pair]
    used.extend(i for slot in squares for pair in slot[:2] for i in pair)
    assert len(used) == len(set(used)) and set(used) <= anchors
    assert (len(slots), len(squares)) == (25, 30)
    known = fill_sum(slots, pivot)
    unknown = next(i for i, keep in enumerate(live) if keep and i not in anchors)
    test = fill_sum(slots, unknown)
    test += example(squares, sum(i*i for i in known)-sum(i*i for i in test))
    known += [i for slot in squares for i in slot[0]]
    assert len(test) == len(known) and sum(test) == sum(known)
    assert (sum(i*i for i in test)-sum(i*i for i in known)) % P == 0

    def direct(indices):
        return prod(1+pow(multiplier(pairs, i) << K, D, P**3) for i in indices) % (P**3)

    residue = direct(test)
    assert residue == direct(known)
    print("Distinct padding labels, subset size, test index, common residue",
          len(used), len(test), unknown, residue)


def main():
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    lengths = production(pairs)
    locator = Locator(P, SEED, pairs, D, K)
    live = screen(pairs)
    start = process_time()
    # Verify the formula on spaced sublists by direct evaluation.
    for step in (2310, 32766):
        sampled = np.zeros_like(live)
        sampled[::step] = live[::step]
        direct = 1
        for i in np.flatnonzero(sampled).tolist():
            direct = direct*(1+pow(multiplier(pairs, i) << K, D, P**3)) % (P**3)
        assert moment_product(sampled, locator) == direct
    modulus = moment_product(live, locator)
    period = (P-1)*P*P
    exponent = pow(2, K*D-1, period)*pow(common(pairs), D, period) % period
    value = (pow(3, exponent, P**3)+1) % (P**3)
    print("Reduced input product, power plus one, naive gcd", modulus, value, gcd(modulus, value))
    for j in range(3):
        assert sum(comb(i, j) for i in (0,4,5)) == sum(comb(i, j) for i in (1,2,6))
    connected_prefix(live)
    print("Largest steps needed in each direction", extension(live), extension(live[::-1]))
    # A proven composite inside the 36-bit survivor set anchors the implication.
    proven, cutoff = next_divisors(pairs, live)
    padding(proven, live, pairs)
    price(int(live.sum())-len(proven), lengths, log2(cutoff))
    print("Projection and graph CPU seconds", process_time()-start)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable the checks")
    ctx.threads = 1
    ctx.prec = 192
    main()
