"""Pair popcounts at the alternating target via isolated runs in the carry word."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb
from time import process_time

from grid_translate_family import E

M = (E-3)//2
B = 1 << 27
ZERO = (0,)*6
INITIAL = (ZERO, (2, 0, 0, 0, -2, 1))


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def exact(m, a, b):
    """Integer count for 0 < a,b and a+b < 2m."""
    weight = a+b-m
    total = 0
    for d in range(min(a, b)+1):
        p = weight-d
        if not 0 <= p <= d:
            continue
        words = (binomial(d, p)+binomial(d-1, p-2))*binomial(m-p, m-d)
        total += words*binomial(a+b-2*d, a-d)
    return total


@cache
def advance(profile, m, a, b):
    """One binary digit of the binomial formula. Duplicate witnesses cancel."""
    output = set()
    for balance, bx, by, bh, be, increment in profile:
        for d, p in product((0, 1), repeat=2):
            residue = m+d+p+balance-a-b
            if residue & 1:
                continue
            x = a-d+bx
            y = b-d+by
            h = m-d+bh
            e = d-p+be
            j = (e & 1)+increment
            if ((x & y) | (h & e) | (p & j)) & 1:
                continue
            state = (residue//2, x//2, y//2, h//2, e//2, j//2)
            output.symmetric_difference_update([state])
    return tuple(sorted(output))


def parity(m, a, b):
    profile = INITIAL
    for i in range(max(m, a, b).bit_length()+1):
        profile = advance(profile, m >> i & 1, a >> i & 1, b >> i & 1)
    return int(ZERO in profile)


def rectangle(m, width, edge):
    """Count pairs, retaining the lexicographically maximal (total, a, b)."""
    states = {INITIAL: (1, (0, 0, 0))}
    for i in range(max(width, m.bit_length())+1):
        next_states = {}
        a_bits = (0, 1) if i < width else (0,)
        b_bits = (int(i == width),) if edge else a_bits
        for profile, (count, best) in states.items():
            for a, b in product(a_bits, b_bits):
                key = advance(profile, m >> i & 1, a, b)
                if not key:
                    continue
                number, peak = next_states.get(key, (0, (-1, 0, 0)))
                candidate = (best[0]+((a+b) << i), best[1]+(a << i), best[2]+(b << i))
                next_states[key] = (number+count, max(peak, candidate))
        states = next_states
    valid = [entry for key, entry in states.items() if ZERO in key]
    return sum(n for n, _ in valid), max((peak for _, peak in valid), default=None)


def diagonal(m, total):
    """Independently enumerate the odd run factors, before orientation is counted."""
    weight = total-m
    if weight < 0:
        return ()
    possibilities = [0]
    for i in range(weight.bit_length()):
        mask = (2 << i)-1
        following = []
        for prefix in possibilities:
            for p in (prefix, prefix+(1 << i)):
                d = weight-p
                e = d-p
                if e < 0 or (m-d) & e & mask:
                    continue
                if p & e & mask and (p-2) & (e+1) & mask:
                    continue
                following.append(p)
        possibilities = following
    terms = []
    for p in possibilities:
        d = weight-p
        first = p & (d-p) == 0
        second = p >= 2 and (p-2) & (d-p+1) == 0
        if first != second:
            terms.append((d, total-2*d))
    return tuple(sorted(terms))


@cache
def support(terms, bound):
    """Number and last occupied index through bound in the XOR of Z^d(1+Z)^u."""
    if not terms or bound < 0:
        return 0, -1
    if terms == ((0, 0),):
        return 1, 0
    count, last = 0, -1
    for bit in (0, 1):
        following = set()
        for d, u in terms:
            if (d-bit) & 1 and not u & 1:
                continue
            following.symmetric_difference_update([((d+1-bit)//2, u//2)])
        number, top = support(tuple(sorted(following)), (bound-bit)//2)
        count += number
        if number:
            last = max(last, 2*top+bit)
    return count, last


def controls():
    checked = 0
    for m in range(2, 10):
        period = (1 << (2*m+1))-1
        target = (period-1)//3
        truth = Counter()
        for x in range(1, period):
            y = (target-x) % period
            if y:
                truth[x.bit_count(), y.bit_count()] += 1
        for total in range(2, 2*m):
            for a in range(1, total):
                b = total-a
                assert exact(m, a, b) == truth[a, b]
                assert parity(m, a, b) == truth[a, b] % 2
                checked += 1
            terms = diagonal(m, total)
            predicted = support(terms, total)
            # At total=m include the two representations using a zero mask.
            occupied = [a for a in range(total+1)
                        if (truth[a, total-a] % 2 or (total == m and a in (0, total)))]
            assert predicted == (len(occupied), max(occupied, default=-1))
        width = m.bit_length()-1
        limit = 1 << width
        for edge in (False, True):
            accepted = [(a+b, a, b) for (a, b), count in truth.items()
                        if a < limit and (b == limit if edge else b < limit) and count % 2]
            corner = rectangle(m, width, edge)
            # A zero first weight is allowed by the digit recurrence.
            if m == limit and edge:
                accepted.append((m, 0, m))
            assert corner == (len(accepted), max(accepted, default=None))
    print("Integer pair counts checked against literal masks", checked)


def prize():
    assert M == 166_096_419 and B < M
    square = rectangle(M, 27, False)
    edge = rectangle(M, 27, True)
    print("Square, count and maximum (total, a, b)", square)
    print("Edge, count and maximum (total, a, b)", edge)
    assert square == (32_326_650_670, (266_759_713, 134_217_727, 132_541_986))
    assert edge == (26_952, (266_759_715, 132_541_987, 134_217_728))
    gap = 2*B-1-edge[1][0]
    assert gap == 1_675_740 and parity(M, B-1, B) == 0
    for offset in (0, 1, gap):
        total = 2*B-1-offset
        terms = diagonal(M, total)
        count, last = support(terms, total//2)
        assert total % 2 or parity(M, total//2, total//2) == 0
        print("Deficit, run factors, odd pairs, largest smaller weight",
              offset, len(terms), 2*count, last)
        if offset == 0:
            assert (len(terms), 2*count, last) == (144, 36_864, 83_048_208)
        elif offset == 1:
            assert not terms
        else:
            assert terms == ((1 << 26, 132_541_987),)
            assert last == edge[1][1] and 2*count == 65_536
        if count:
            assert parity(M, last, total-last)


def coarse_checks():
    """Independently expand the unmarked carry denominator by its two-step recurrence."""
    for shift, radius in ((17, 14), (18, 8), (19, 5), (20, 3)):
        depth, bound = M >> shift, B >> shift
        mask = (1 << (bound+1))-1
        # Index by x degree and pack y coefficients into the bits of each entry.
        # Three trailing zeroes permit negative indices for degrees below zero.
        previous = [0]*(bound+4)
        current = [1]+[0]*(bound+3)
        hits = []
        for k in range(1, depth+1):
            following = [0]*(bound+4)
            for i in range(min(2*k, bound)+1):
                middle = current[i-1]
                value = ((current[i] << 1) ^ middle ^ (middle << 1) ^ (middle << 2)
                         ^ (current[i-2] << 1) ^ (previous[i-3] << 1) ^ (previous[i-1] << 3))
                following[i] = value & mask
            previous, current = current, following
            if k >= depth-radius:
                for v, w in product(range(radius+1), repeat=2):
                    if current[bound-v] >> (bound-w) & 1:
                        hits.append((depth-k, v, w))
        assert hits == [(0, 1, radius), (0, radius, 1)]
        print("Coarse power, depth, bound, first nonzero triples", shift, depth, bound, hits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    start = process_time()
    controls()
    prize()
    coarse_checks()
    print("CPU seconds", round(process_time()-start, 3))
