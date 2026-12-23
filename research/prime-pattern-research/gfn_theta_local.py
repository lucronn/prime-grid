"""Exact transfer of a fixed interval of theta walk choices over binary digits."""

from collections import Counter
from functools import cache
from math import isqrt
from random import Random


def toggle(collection, state):
    if state in collection:
        collection.remove(state)
    else:
        collection.add(state)


def direct_rows(n):
    """Build all d at once. Bit i records cost 8i at fixed n."""
    budget = (n-1)//8
    offset = (n-1)//2

    @cache
    def upward(c):
        if c == 0:
            return 1
        result = 0
        for s in range(c//2+1):
            if s & ~(offset+c):
                continue
            bits = upward(c//2-s)
            while bits:
                low = bits & -bits
                position = c+4*(low.bit_length()-1)
                if position <= budget:
                    result ^= 1 << position
                bits ^= low
        return result

    row = 0
    for c in range(budget+1):
        row ^= upward(c)
    top = 1
    while (1 << (top+1))*((1 << (top+1))-2) <= n-1:
        top += 1

    def downward(level, c, remaining, variant):
        if level < 2:
            return 1
        result = 0
        weight = (1 << level)*((1 << level)-2)
        for k in range(remaining//weight+1):
            if variant == 0 and k & (n+4*c+k):
                continue
            if variant == 1 and k & (n+k):
                continue
            rest = downward(level-1, k+2*c, remaining-weight*k, variant)
            result ^= rest << (weight*k//8)
        return result

    assert row == downward(top, 0, n-1, 0)
    return row, [(row ^ downward(top, 0, n-1, mode)).bit_count() for mode in (1, 2)]


def check_rows():
    limit = 1025
    triangular = [(x*x-1)//8 for x in range(1, isqrt(limit)+1, 2)]
    power = sum(1 << i for i in triangular)
    columns = []
    for _ in range(1, limit+1, 8):
        columns.append(power)
        next_power = 0
        for shift in triangular:
            next_power ^= power << (8*shift)
        power = next_power & ((1 << 129)-1)
    tests = ones = first = second = 0
    for n in range(1, limit+1, 8):
        row, controls = direct_rows(n)
        first += controls[0]
        second += controls[1]
        for i in range((n-1)//8+1):
            position = (n-1)//8-i
            bit = (row >> position) & 1
            assert bit == (columns[i] >> position) & 1
            tests += 1
            ones += bit
    for c in range(129):
        for s in range(c//2+1):
            assert bool(s & ~c) == bool(s & ~(c+128))
    assert first and second
    print("Rows, ones, omitted tail and omitted test failures", tests, ones, first, second)


def triple(n, tail, u, j, suppress_borrow=False):
    """Parity over all t, with fixed U,J and c at the upper boundary."""
    boundary = n+16*tail+2*u
    base = (n+4*tail, j, n+8*tail+j, u-2*j)
    width = max(boundary, n+8*tail+j, 2*j).bit_length()+1
    # Read the signed constants once. The final column has the sign bit.
    digits = [(b % (1 << width)).to_bytes((width+7)//8, "little") for b in (*base, boundary)]
    states = {(0, 0, 0, 0)}
    peak = steps = 0
    for p in range(width):
        a, b, c, d, allowed = ((data[p//8] >> (p % 8)) & 1 for data in digits)
        following = set()
        peak = max(peak, len(states))
        assert peak <= 18
        for first, second, third, fourth in states:
            for x in (0, 1):
                steps += 1
                high = first+a+x
                middle = second+b-6*x
                other = third+c-2*x
                low = fourth+d+8*x
                if (x & high) or (middle & other & 1) or (low & 1 & ~allowed):
                    continue
                carry = (high//2, middle//2, other//2, low//2)
                if suppress_borrow:
                    carry = tuple(max(0, value) for value in carry)
                toggle(following, carry)
        states = following
        if not states:
            break
    terminal = (0, 0, 0, int(u < 2*j))
    return int(terminal in states), peak, steps


def admissible(n, tail, choices):
    for k in reversed(choices):
        if k < 0 or k & (n+4*tail+k):
            return False
        tail = 2*tail+k
    return True


def literal_triple(n, tail, u, j):
    return sum(admissible(n, tail, (u-2*j+8*t, j-6*t, t)) for t in range(j//6+1))


def check_triples():
    rng = Random(132031)
    cases = [(n, c, u, j) for n in (1, 17, 73, 257) for c in (0, 1, 3)
             for u in range(32) for j in range(48)]
    cases.extend((1+8*rng.randrange(8192), rng.randrange(1024), rng.randrange(4096),
                  rng.randrange(4096)) for _ in range(512))
    peak = wrong_tail = no_borrow = no_xor = odd = visits = 0
    for n, c, u, j in cases:
        value, live, steps = triple(n, c, u, j)
        count = literal_triple(n, c, u, j)
        assert value == count % 2, (n, c, u, j, count, value)
        peak = max(peak, live)
        visits += steps
        odd += value
        wrong_tail += value != literal_triple(n, 0, u, j) % 2
        no_borrow += value != triple(n, c, u, j, True)[0]
        no_xor += value != bool(count)
    assert wrong_tail and no_borrow and no_xor
    print("Triple tests, odd, peak, transitions", len(cases), odd, peak, visits)
    print("Wrong boundary, missing borrow, union failures", wrong_tail, no_borrow, no_xor)


def check_replacements():
    accepted = rejected = 0
    for n in range(1, 258, 8):
        for c in range(64):
            first = admissible(n, c, (0, 7, 0))
            second = admissible(n, c, (8, 1, 1))
            assert first and second == (n % 16 == 1)
            accepted += second
            rejected += not second
    print("Replacement pairs, excluded pairs", accepted, rejected)

    subsets = 0
    for m in range(1, 10):
        c = sum(1 << (7*i) for i in range(m))
        n = 1+(1 << (8*m))
        for mask in range(1 << m):
            t = 4*sum(1 << (7*i) for i in range(m) if mask >> i & 1)
            assert admissible(n, c, (8*t, 24*c-6*t, t))
            subsets += 1

    for stride in (6, 7):
        peak = attempts = checks = 0
        for m in (*range(1, 17), 31, 32, 63, 64, 127, 128, 255, 256, 511, 512):
            c = ((1 << (stride*m))-1)//((1 << stride)-1)
            n = 1+(1 << (8*m))
            value, live, steps = triple(n, c, 48*c, 24*c)
            assert value == int(m % 2 == 0)
            checks += 1
            peak = max(peak, live)
            attempts += steps
        print("Digit spacing, checks, peak and attempts", stride, checks, peak, attempts)
    print("Explicit subset paths", subsets)


def block(n, width, start, tail, cost):
    """Whole c-block transfer. Level zero has weight one inside the block."""
    if cost < start or (cost-start) % 4 or start < tail << width:
        return 0
    interior = (cost-start)//4
    span = ((1 << (2*(width-1)))-1)//3
    mask = (1 << width)-1
    states = {(0, 0, 0, 0)}
    length = max(n+2*start, interior).bit_length()+1
    for p in range(length):
        # c_j <= start/2^j, so a bit at p+j beyond the start is impossible.
        active = min(width, max(0, start.bit_length()-p))
        digits = []
        for pattern in range(1 << max(0, active-2)):
            total = sum(1 << (2*(i+1)) for i in range(active-2) if pattern >> i & 1)
            digits.append((pattern << 2, total))
        following = set()
        nbits = mask if (n >> p) & 1 else 0
        fixed = (start >> p) & 1
        goal = (interior >> p) & 1
        last = (tail >> (p-1)) & 1 if p else 0
        for previous, borrow, carry, subtotal in states:
            shifted = (previous >> 1) | (last << (width-1))
            allowed = nbits ^ previous ^ carry
            next_carry = (previous & carry) | (nbits & (previous | carry))
            first = (subtotal+goal) & 1
            if first and active < 2:
                continue
            for pattern, total in digits:
                current = pattern | (first << 1) | fixed
                k = current ^ shifted ^ borrow
                if k & ~allowed:
                    continue
                next_borrow = (shifted & borrow) | (~current & (shifted | borrow))
                next_sum = (subtotal+total+first)//2
                assert 0 <= next_sum < span
                toggle(following, (current, next_borrow, next_carry, next_sum))
        states = following
        if not states:
            break
    return int((0, 0, 0, 0) in states)


def literal_costs(n, width, start, tail):
    def paths(j, current, cost):
        if j == width:
            if current == tail:
                yield cost
            return
        for child in range(current//2+1):
            k = current-2*child
            if not k & (n+4*child+k):
                yield from paths(j+1, child, cost+(current << (2*j)))
    return Counter(paths(0, start, 0))


def check_blocks():
    total = double = perturbed = misses = 0
    for width in range(2, 7):
        for n in (17, 73):
            for tail in (0, 1):
                for start in range(25):
                    counts = literal_costs(n, width, start, tail)
                    for cost, count in list(counts.items()):
                        assert block(n, width, start, tail, cost) == count % 2
                        total += 1
                        double += count >= 2
                        for offset in (1, 4):
                            other = block(n, width, start, tail, cost+offset)
                            assert other == counts[cost+offset] % 2
                            perturbed += 1
                            misses += other != count % 2
    print("Block tests, repeated, perturbed, changed", total, double, perturbed, misses)
    assert double and misses


def check_rank():
    panels = rows = 0
    for width in range(2, 6):
        size = 1 << width
        for n in (17, 73):
            for tail in (0, 1):
                starts = range(size*tail, size*(tail+1))
                envelope = [sum((a >> i) << (2*i) for i in range(width)) for a in starts]
                basis = {}
                for a, maximum in zip(starts, envelope, strict=True):
                    counts = literal_costs(n, width, a, tail)
                    assert max(counts) == maximum and counts[maximum] == 1
                    row = sum((counts[v] % 2) << i for i, v in enumerate(envelope))
                    while row and row.bit_length() in basis:
                        row ^= basis[row.bit_length()]
                    assert row
                    basis[row.bit_length()] = row
                    rows += 1
                assert len(basis) == size
                panels += 1
    print("Full rank panels and rows", panels, rows)
    for stride in (6, 7):
        for m, expected in enumerate((2, 5, 12), 1):
            c = sum(1 << (stride*i) for i in range(m))
            assert 4*c+1 <= 100_000
            assert literal_triple(1+(1 << (8*m)), c, 48*c, 24*c) == expected


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    check_rows()
    check_triples()
    check_replacements()
    check_blocks()
    check_rank()
