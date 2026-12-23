"""Norm continuations, complete affine covers and exact box counts on binary jumps."""

from collections import Counter
from itertools import product
from math import isqrt

from pell import floor_sum
from prime_norm_half_fiber import MUL, euler7, expand, terms


def rank(words):
    basis = {}
    for word in words:
        while word and word.bit_length() in basis:
            word ^= basis[word.bit_length()]
        if word:
            basis[word.bit_length()] = word
    return len(basis)


def positive(limit):
    """Count positive norms at all labels 31 modulo 96, independently of the signed tails."""
    counts = Counter()
    for x in range(1, isqrt(limit//4)+1, 2):
        if not x % 3:
            continue
        for y in range(1, isqrt((limit-4*x*x)//3)+1, 2):
            value = 4*x*x+3*y*y
            if value % 96 == 31:
                counts[value] += 1
    return counts


def theta(size, unit, stop):
    return [size*j*j+unit*j for j in range(-3, 4) if size*j*j+unit*j < stop]


def branches(m, rho):
    y_table = {((y*y-9)//32) % m: y for y in range(-8*m+3, 8*m, 16)}
    assert len(y_table) == m
    for x in range(-6*m+1, 6*m, 4):
        if not x % 3:
            continue
        first = (x*x-1)//24
        y = y_table[(rho-first) % m]
        carry, residue = divmod(first+(y*y-9)//32, m)
        assert 0 <= carry < 4*m and residue == rho
        word = 0
        for j, k in product(theta(6*m, x, 16*m), theta(8*m, y, 16*m)):
            if j+k < 16*m:
                word ^= 1 << (j+k)
        yield x, carry, word


def continuations():
    stats = Counter()
    counts = positive(31+96*16*64**2)
    for p in range(1, 7):
        m = 2**p
        whole = (1 << (16*m))-1
        for rho in range(m):
            rows = list(branches(m, rho))
            normalized = [word & ((1 << (12*m))-1) for _, _, word in rows]
            shifted = [word << carry & whole for _, carry, word in rows]
            assert rank(normalized) == len(rows) == 2*m
            assert rank(shifted) >= len({carry for _, carry, _ in rows})
            stats["full rank"] += 1
            stats["short prefix losses"] += rank([w & ((1 << (2*m))-1) for w in normalized]) < 2*m
            total = dropped = 0
            for i in range(len(rows)):
                total ^= shifted[i]
                dropped ^= rows[i][2]
            direct = sum((counts[31+96*(rho+m*j)] % 2) << j for j in range(16*m))
            assert total == direct
            stats["dropped carry"] += total != dropped
            stats["norm coefficients"] += 16*m
    assert stats["short prefix losses"] and stats["dropped carry"]
    print("continuations", dict(stats))


def aligned():
    stats = Counter()
    for m in (2, 4, 8):
        for rho in range(m):
            target = 100*m*m+rho
            other = 40*m*m+rho
            base = dict((x, (carry, word)) for x, carry, word in branches(m, target % m))
            for offset in (target-other, target-other-1, 0):
                second = list(branches(m, (target-offset) % m))
                for weight in (1, 2):
                    words = []
                    for x, carry, word in second:
                        first_carry, raw = base[x]
                        displacement = (offset+((target-offset) % m))//m+carry-first_carry
                        assert displacement >= 0
                        mask = (1 << (12*m))-1
                        high = word << displacement & mask
                        if offset:
                            assert not high
                        else:
                            assert high == raw & mask
                        # The only possible joint weights on this prefix are 0, 1, 1 XOR 2.
                        words.append((raw ^ high if weight == 1 else raw) & mask)
                    if offset:
                        assert rank(words) == 2*m
                        stats["separated"] += 1
                    elif weight == 1:
                        assert rank(words) == 0
                        stats["coincident cancellation"] += 1
                    else:
                        assert rank(words) == 2*m
                        stats["coincident distinct"] += 1
    print("alignment", dict(stats))


def first(r):
    return 2*r*r+r


def second(s):
    return 24*s*s+9*s


def address(target, r, bits):
    """Lift the unique second-coordinate residue using the odd derivative."""
    u = target-first(r)
    s = u % 2
    precision = 1
    while precision < bits:
        precision = min(2*precision, bits)
        modulus = 1 << precision
        s = (s+(u-second(s))*pow(48*s+9, -1, modulus)) % modulus
    return s


def affine():
    stats = Counter()
    for b in range(1, 8):
        m, step = 2**b, 2**((b-1)//2)
        for target in range(m):
            direct = {(target-second(s)) % m: s for s in range(m)}
            values = [direct[first(i) % m] for i in range(m)]
            assert len(set(values)) == m
            for i in range(step):
                delta = (values[i+step]-values[i]) % m
                assert delta % step == 0
                derivative = -(4*i+1)*pow(48*values[i]+9, -1, m) % m
                for r in range(i, m, step):
                    assert (values[i]+delta*((r-i)//step)) % m == values[r] == address(target, r, b)
                    stats["secants"] += 1
                    stats["tangent misses"] += (values[i]+(r-i)*derivative) % m != values[r]
            if b > 4:
                continue
            for slope, intercept in product(range(m), repeat=2):
                hits = [i for i in range(m) if (slope*i+intercept) % m == values[i]]
                assert len(hits) <= m//step
                assert sum(i < 2*step for i in hits) <= 2
                stats["maps"] += 1
            for length in range(1, m+1):
                width = min(step, (length+1)//2)
                for i in range(width):
                    delta = values[(i+width) % m]-values[i]
                    assert delta % (width & -width) == 0
                    assert all((values[i]+delta*j) % m == values[r]
                               for j, r in enumerate(range(i, length, width)))
                assert width == (min(2*step, length)+1)//2
                stats["covered intervals"] += 1
    assert stats["tangent misses"]
    print("affine", dict(stats))


def clip(target, bits, stats):
    width = 2**bits
    x_limit = isqrt(8*target+1)
    y_limit = isqrt((32*target)//3+9)
    lo, hi = -((x_limit+1)//4), (x_limit-1)//4
    bottom, top = -((y_limit+3)//16), (y_limit-3)//16
    step = min(2**((bits-1)//2), (hi-lo+2)//2)
    count = 0
    for i in range(lo, lo+step):
        n = 1+(hi-i)//step
        start = address(target, i, bits)
        delta = address(target, i+step, bits)-start
        found = floor_sum(n, width, -delta, top-start)-floor_sum(n, width, -delta, bottom-1-start)
        count += found
        stats["empty"] += found == 0
        stats["patches"] += 1
    direct = sum((first(i)+second(j)-target) % width == 0
                 for i in range(lo, hi+1) for j in range(bottom, top+1))
    assert direct == count
    return count


def rows():
    maximum = 127+480*(7+3*12)
    norms = positive(maximum)
    euler = euler7((maximum-7)//24)
    tags = terms(4)
    stats = Counter()
    for anchor, delta in product(range(8), range(9, 13)):
        a, step = 127+480*anchor, 480*delta
        marks = []
        for i in range(4):
            label = a+i*step
            target = (label-31)//32
            bits = target.bit_length()
            exact = clip(target, bits, stats)
            assert exact == norms[label] and exact % 2 == euler[(label-7)//24]
            marks.append(exact % 2)
            for low in range(1, bits):
                earlier = clip(target, low, stats)
                stats["early false"] += earlier != exact
                stats["early parity"] += (earlier-exact) % 2
            stats["slots"] += 1
        terminal = (a+3*step-7)//24
        series = expand(euler[:terminal+1], step//24, 2)
        for row in range(4):
            answer = 0
            for i, mark in enumerate(marks):
                answer ^= tags[4*row+3-i]*mark
            actual = MUL[tags[4*row]][series[terminal]] if row else series[terminal-step//24]
            assert actual == answer
            stats["words"] += 1
    print("rows", dict(stats))


def physical():
    k = 166_096_420
    assert 56*(2**(5+7+58-2*72)+2**-1000) < 2**-68
    assert 16*5**2 >= 3**4 and 4**4 < 5*3**4
    assert (6*16)**4*336 < 2**36
    assert 150//2-8 == 67
    assert 365*86400*320*10**9*8 < 2**67
    print("last normalized rank exponent", k-72+1, "last affine map exponent lower", k-18)


if __name__ == "__main__":
    continuations()
    aligned()
    affine()
    rows()
    physical()
