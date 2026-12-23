"""Joint shift codes and exact low-bit deletion in the reflected theta product."""

from collections import Counter
from itertools import combinations, islice
from math import comb, gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein import coefficients, factor
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelalias import root
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelspacing import PRIMES, NU
from structure import primes_through


BIG = [p for p in PRIMES if p > 512]
SMALL = [p for p in PRIMES if 17 < p <= 512]
N = len(BIG)
FIELD = 4099


def subset(rank):
    """Unrank a weight-N word of length 2N using one binomial recurrence."""
    count = comb(2*N, N)
    assert 0 <= rank < count
    result = []
    left = N
    for i in range(2*N):
        zero = count*(2*N-i-left)//(2*N-i)
        if rank >= zero:
            result.append(i)
            rank -= zero
            count -= zero
            left -= 1
        else:
            count = zero
    assert not rank and not left
    return result


def rerank(word):
    # Colexicographic rank of the reflected positions is the lexicographic word rank.
    return sum(comb(2*N-1-i, j) for j, i in enumerate(reversed(word), 1))


def checksum_words():
    # Every orbit has exactly one translate of zero index sum.
    subsets = combinations(range(23), 11)
    words = [frozenset(row) for row in islice((v for v in subsets if sum(v) % 23 == 0), FIELD)]
    assert len(words) == len(set(words)) == FIELD
    return words


def syndromes(word):
    return sum(word) % FIELD, sum(i*i for i in word) % FIELD


def encode(word, table):
    a, b = syndromes(word)
    labels = {(BIG[i//2], (1, -1)[i % 2]) for i in word}
    labels.update((SMALL[i], 1) for i in table[a])
    labels.update((SMALL[i], -1) for i in table[b])
    return labels


def exchange_examples():
    # Both swaps replace the two components of a single prime.
    base = [2, 3]+list(range(10, N+8))
    other = [1, 4]+base[2:]
    assert len(base) == len(other) == N
    x, y = syndromes(base), syndromes(other)
    assert x[0] == y[0] and x[1] != y[1]
    assert len({i//2 for i in set(base)-set(other)}) == 1
    return base, other


def guards():
    assert len(PRIMES) == 1645 and N == 1621 and len(SMALL) == 23
    assert FIELD in primes_through(FIELD) and FIELD > 2*N
    assert BIG[0]*BIG[1] > 1 << 18 and BIG[0]*SMALL[0]*SMALL[1] > 1 << 18
    assert comb(23, 11)//23 >= FIELD
    cap = comb(2*N, N)
    bits = cap.bit_length()-1
    assert bits >= 3200
    table = checksum_words()
    samples = [0, 1, 2, 123456789, (1 << (bits-1))+77, (1 << bits)-1]
    words = [subset(r) for r in samples]
    assert [rerank(w) for w in words] == samples
    words.extend(exchange_examples())
    codes = [encode(w, table) for w in words]
    directed = 0
    for first in codes:
        for second in codes:
            if first == second:
                continue
            primes = {p for p, _ in first-second}
            assert prod(primes) > 1 << 18
            directed += 1
    wheel = prod(p for p in primes_through(65536)
                 if p >= 5 and (p <= 1024 or p % 8 in (1, 7)))
    checks = 0
    for p in SMALL+BIG:
        rho = root(p)
        modulus = p*p
        stride = wheel*pow(2, NU+2, modulus) % modulus
        assert gcd(stride, modulus) == p
        for x, y in ((1, 0), (-3, 2), (17, 12)):
            center = x+(1 << 17)*stride
            for mask in range(4):
                plus = -(center+rho*y)*(mask & 1) % modulus
                minus = -(center-rho*y)*(mask >> 1) % modulus
                address = (plus+minus)*pow(8, -1, modulus) % modulus
                height = (plus-minus)*pow(4*rho, -1, modulus) % modulus
                assert (4*address+2*rho*height) % modulus == plus
                assert (4*address-2*rho*height) % modulus == minus
                for v in (plus, minus):
                    if v:
                        assert v % p != 0
                checks += 1
    period = prod(p*p for p in SMALL+BIG)
    print("Primary, bits, checksum words, prime-square bits, max shift bits",
          2*N, bits, comb(23, 11)//23, period.bit_length(), period.bit_length()+bits)
    print("Directed checks and local solves", directed, checks)


def centered(n, m):
    return (n+m//2) % m-m//2


def offsets(x, y, stride, q, p, by_height):
    rho = root(p)
    modulus = p*p
    address = -rho*y*pow(4, -1, modulus) % modulus
    height = -(x+2*q*stride)*pow(2*rho, -1, modulus) % modulus

    def select(value, bit):
        if bit and value % 2 == 0:
            value += modulus
        return centered(value, (1+int(bit))*modulus)

    return select(height, by_height), select(address, not by_height)


def remap(series, y, center, stride, by_height, shifts):
    period = stride//4
    target = y//2-1
    scale_y, scale_x = (2, 1) if by_height else (1, 2)
    nudge, offset = shifts

    def key(n, e):
        tag = (n if by_height else e) % 2
        h, hrem = divmod(n-nudge*tag, scale_y)
        v, vrem = divmod(e-offset*tag, scale_x)
        assert hrem == vrem == 0
        return h, v

    right = Counter()
    for n in range(target//3+1):
        for f, _ in series.get(n, ()):
            right[key(target-3*n, center+3*f)] += 1
    histogram = Counter()
    for n in range(target+1):
        for e, _ in series.get(n, ()):
            h, v = key(n, e)
            for i in range(-4, 4):
                histogram[i] += right[h, v-i*(period//scale_x)]
    return histogram


def miniature():
    wheel, k, d, q = 17*23, 6, 5, 2
    size = wheel << k
    stride = size//q
    series = factor(size//2-1)
    stats = Counter()
    for fraction in (20, 45, 70, 95):
        y = 2*(size*fraction//200)
        if y % 3 == 0:
            y += 2
        terms = coefficients(series, y)[0]
        origins = [x for x in range(1, stride, 4)
                   if (2*y*y-x*x+1) % (2 << d) == 1 << d
                   and gcd(2*y*y-x*x, wheel) == 1]
        for x in (origins[0], origins[-1]):
            center = (x-1)//4
            expected = Counter({i: terms[center+i*stride//4] for i in range(-4, 4)})
            stats["starts"] += 1
            stats["integer hits"] += sum(expected.values())
            for p in (17, 23):
                for by_height in (False, True):
                    t, s = offsets(x, y, stride, q, p, by_height)
                    assert abs(t) <= p*p and abs(s) <= p*p
                    assert 2*(size+2*abs(t))**2 < (2*size-4*abs(s))**2
                    actual = remap(series, y, center, stride, by_height, (t, s))
                    assert actual == expected
                    stats["nodes"] += 2*4*q-1
                    wrong = remap(series, y, center, stride, by_height, (-t, s))
                    plain = remap(series, y, center, stride, by_height,
                                  (1, 0) if by_height else (0, 1))
                    stats["bad sign"] += wrong != expected
                    stats["plain"] += plain != expected
    assert stats["bad sign"] and stats["plain"]
    print("Compressed trees", dict(stats))


if __name__ == "__main__":
    guards()
    miniature()
