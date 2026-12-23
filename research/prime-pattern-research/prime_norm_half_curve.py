"""Exact Newton degrees and interval clipping for the signed norm graph."""

from collections import Counter
from itertools import combinations, product
from math import comb, prod

from prime_norm_half_fiber import euler7
from prime_norm_half_jump import address, first, positive, second
from prime_norm_public_sieve import prime


def order(n):
    assert n
    return (n & -n).bit_length()-1


def weight(m, step_bits=0):
    assert m > 0
    return (step_bits+3)*m-4+(m % 2)


def coefficients(values):
    row = values
    result = []
    while row:
        result.append(row[0])
        row = [b-a for a, b in zip(row, row[1:])]
    return result


def interpolants():
    stats = Counter()
    for b in range(1, 8):
        q = 1 << b
        inverse = {second(s) % q: s for s in range(q)}
        for a, r in product(range(q), repeat=2):
            assert address(a, r, b) == inverse[(a-first(r)) % q]
            stats["inverse"] += 1
    precision = 320
    targets = (0, 1, 3, 9, 51, 99)
    for start, step in product((-19, 0, 7), (1, 2, 3, 8, -4)):
        rows = []
        for a in targets:
            values = [address(a, start+i*step, precision) for i in range(49)]
            coeff = coefficients(values)
            rows.append(coeff)
            for m in range(1, 49):
                assert order(coeff[m]) == weight(m, order(step))
                stats["differences"] += 1
            for b in (5, 10, 16, 32, 64, 128):
                q = 1 << b
                degree = max(m for m in range(1, 49) if weight(m, order(step)) < b)
                assert degree < 48 and coeff[degree] % q
                assert all(v % q == 0 for v in coeff[degree+1:])
                for i in (degree, 48):
                    predicted = sum(c*comb(i, j) for j, c in enumerate(coeff[:degree+1]))
                    assert (predicted-values[i]) % q == 0
                    stats["interpolations"] += 1
                assert (sum(coeff[j]*comb(degree, j) for j in range(degree))-values[degree]) % q
                stats["omitted last"] += 1
        for i, j in combinations(range(len(targets)), 2):
            delta = order(targets[i]-targets[j])
            for m in range(49):
                expected = delta if not m else delta+4+weight(m, order(step))
                assert order(rows[i][m]-rows[j][m]) == expected
                stats["shared"] += 1
    print("Newton", dict(stats))


def divided():
    stats = Counter()
    data = {x: address(3, x, 96) for x in range(-4, 9)}
    for n in (2, 3, 4, 8):
        for group in combinations(data, n+1):
            den = [prod(x-y for y in group if y != x) for x in group]
            scale = prod(y-x for x, y in combinations(group, 2))
            total = sum(data[x]*(scale//d) for x, d in zip(group, den))
            valuation = order(total)-order(scale)
            expected = 2*n-4+n.bit_count()+(n % 2)
            if n == 3:
                stats["higher"] += valuation > expected
            else:
                assert valuation == expected
                stats["exact"] += 1
            s = (group[-1]-group[0]).bit_length()
            maximum = sum(min(n, 2**(s-i)-1) for i in range(1, s))
            assert max(map(order, den)) <= maximum
    assert stats["higher"]
    print("divided", dict(stats))


def newton_parity(word, size):
    """Subset zeta transform in parallel over a binary word."""
    step = 1
    while step < size:
        lower = ((1 << size)-1)//((1 << step)+1)
        word ^= (word & lower) << step
        step *= 2
    return word


def intervals():
    stats = Counter()
    for bits in range(1, 6):
        q = 1 << bits
        for target, origin in product((0, 1, 3, 5), (0, -3)):
            graph = [address(target, origin+j, bits) for j in range(q)]
            for start, length in product(range(q), range(1, q+1)):
                flags = [int((value-start) % q < length) for value in graph]
                word = sum(v << j for j, v in enumerate(flags))
                base = q-(length & -length)
                assert newton_parity(word, q).bit_length() == base+1
                stats["parity"] += 1
                stats["naive length"] += base != q-length
                if length == q or q > 16:
                    continue
                exp = coefficients(flags*4)
                for u in (2, 3, 5):
                    top = base+(u-1)*q//2
                    assert exp[top] % (1 << u) and all(c % (1 << u) == 0 for c in exp[top+1:])
                    stats["lifted"] += 1
    assert stats["naive length"]
    print("intervals", dict(stats))


def check_support(word, size):
    assert word
    degree = max(i.bit_count() for i in range(size) if word >> i & 1)
    image = newton_parity(word, size)
    assert newton_parity(image, size) == word
    distance = size >> degree
    assert image.bit_count() >= distance
    if word.bit_count() == 1:
        assert image.bit_count() == distance
    return image.bit_count() == distance


def support():
    stats = Counter()
    for size, limit in ((8, 8), (16, 3)):
        for length in range(1, limit+1):
            for group in combinations(range(size), length):
                word = sum(1 << j for j in group)
                stats["tight"] += check_support(word, size)
                stats["vectors"] += 1
        assert newton_parity(1 << (size-1), size).bit_count() == 1
        assert newton_parity(1, size).bit_count() == size
    width, k = 16, 8
    size = 1 << (k-2)
    counts = positive(2**width-1)
    euler = euler7((2**width-1-7)//24)
    words = []
    compatible = Counter()
    relaxed = Counter()
    for label in range(31, 2**width, 96):
        target = (label-31)//32
        word = 0
        for x in range(size):
            r = x-size//2
            s = address(target, r, width-2)
            if s >= 2**(width-3):
                s -= 2**(width-2)
            if -size//4 <= s < size//4:
                assert first(r)+second(s) == target
                word |= 1 << x
                for d in range(5, 9):
                    if (label+1) % 2**d == 0:
                        relaxed[d, x] += 1
                    if order(label+1) == d:
                        compatible[d, x] += 1
        assert word.bit_count() == counts[label]
        assert word.bit_count() % 2 == euler[(label-7)//24]
        if prime(label):
            assert word.bit_count() == 1
            stats["primes"] += 1
        if word:
            check_support(word, size)
        stats["multiple"] += word.bit_count() >= 2
        words.append(word)
    assert compatible and all(c <= 2**(k-d+1) for (d, _), c in compatible.items())
    assert all(c <= 2**(k-d+2) for (d, _), c in relaxed.items())
    stats["weaker condition"] = sum(c > 2**(k-d+1) for (d, _), c in relaxed.items())
    for step in (1, 5):
        for at in range(len(words)-2*step):
            for mask in range(1, 8):
                merged = 0
                union = 0
                for j in range(3):
                    if mask >> j & 1:
                        merged ^= words[at+j*step]
                        union |= words[at+j*step]
                if merged:
                    check_support(merged, size)
                stats["aggregates"] += 1
                stats["cancellations", step] += merged != union
    assert stats["weaker condition"] and stats["cancellations", 5]
    print("support", dict(stats), "labels", len(words), "dyadic fibers", len(compatible))


def table(bits):
    """Last nonzero index and explicit suffix bits after the known low zeros and one."""
    m = (bits+3)//3
    while weight(m) >= bits:
        m -= 1
    assert weight(m) < bits <= weight(m+1)
    return m, (bits+3)*m-3*m*(m+1)//2-(m+1)//2


def costs():
    k = 166_096_420
    bits = 2*k-5
    for n in (2, 4, 8, 16, 1024, 2**20, 2**21, 2**22, 2**23):
        depth = max(0, (bits+3)//n-2)
        assert weight(n, depth) >= bits
        assert not depth or weight(n, depth-1) < bits
        print("n, sufficient patch bits", n, depth)
    annual = 365*86400*320*10**9*8
    for precision in (bits, bits+3, bits-k-148):
        degree, remaining = table(precision)
        print("bits, degree, payload bits, seconds, first-row years", precision, degree, remaining,
              remaining/(320*10**9*8), remaining*(2**22-1)/annual)
    assert 5**1000 < 2**2322
    exceptional = (322*(k-2)+999)//1000+64_000_000-117_521_799-376
    print("exception exponent", exceptional)


if __name__ == "__main__":
    interpolants()
    divided()
    intervals()
    support()
    costs()
