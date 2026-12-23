"""Integer letter counts and their two marked derivatives on the cone."""

from array import array
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_cmcycle import (
    IDENTITY, determinant, graph, mobius, mult, shift, target, trace_label,
)


def reduced_counts(bound):
    """H(-D) by all positive reduced forms, including square contents."""
    counts = array("H", [0])*(bound+1)
    for a in range(1, isqrt(bound//3)+1):
        for b in range(1, a+1, 2):
            start = 4*a*a-b*b
            if start <= bound:
                counts[start] += 1
            step = 4*a
            weight = 1 if a == b else 2
            for delta in range(start+step, bound+1, step):
                counts[delta] += weight
    return counts


def multiplicity(delta, counts, strip=True):
    if strip:
        while delta % 25 == 0:
            delta //= 25
    assert delta % 8 == 7
    local = (1, 0, 2, 2, 0)[delta % 5]
    return local*counts[delta]


def arithmetic(d, counts):
    words = Counter()
    bound = 4 << d
    failures = labels = 0
    for scale in (1, 5):
        for y in range(1, isqrt((bound-1)//scale)+1, 2):
            label = scale*y*y
            delta = scale*(bound-label)
            twice = multiplicity(delta, counts)
            assert twice % 2 == 0
            failures += twice != multiplicity(delta, counts, False)
            labels += 1
            if twice:
                words[label] = twice//2
    assert sum(words.values()) == 1 << d
    return words, labels, failures


def compare_words(words):
    # Direct left multiplication by the integral three-dimensional letters.
    actual = [Counter() for _ in words]

    def visit(a, b, c, depth):
        if depth:
            actual[depth][a[0]+b[1]+c[2]+(1 << depth)] += 1
        if depth+1 < len(words):
            for sign in (1, -1):
                u = tuple(sign*x for x in b)
                v = tuple(2*sign*(y-x)-z for x, y, z in zip(a, b, c))
                w = tuple(2*sign*(y-3*x)+z for x, y, z in zip(a, b, c))
                visit(u, v, w, depth+1)

    visit(*IDENTITY, 0)
    assert actual == words


def reflected(k):
    bound = 4 << (2*k)
    checks = 0
    for a, b in ((-1, -1), (1, 1), (1, -1), (-1, 1), (0, 0)):
        actual = Counter()
        for part in product((-1, 1), repeat=k-int(a != 0)):
            word = (a,)+part+(b,)+part[::-1] if a else part+part[::-1]
            actual[trace_label(word)] += 1
        # x^2 and the remaining two positive odd coordinates.
        scale = 5 if a*b == -1 else 1
        if not a:
            m, p, q = 2, 1, 5
        elif a != b:
            m, p, q = 1, 1, 2
        elif a == 1:
            m, p, q = 1, 5, 10
        else:
            m, p, q = 1, 5, 2
        predicted = Counter()
        for y in range(1, isqrt((bound-1)//scale)+1, 2):
            label = scale*y*y
            rhs = m*(bound-label)
            for v in range(1, isqrt(rhs//q)+1, 2):
                rest = rhs-q*v*v
                u = isqrt(rest//p)
                if u % 2 and p*u*u == rest:
                    predicted[label] += 1
            checks += 1
        assert actual == predicted
    return checks


def primitive(words, width):
    result = [Counter()]
    modulus = 4*width
    for d, table in enumerate(words[1:], 1):
        inverse = {target(pow(5, r, modulus), d, modulus): r for r in range(width)}
        assert len(inverse) == width
        residual = Counter()
        for label, count in table.items():
            residual[inverse[label % modulus]] += count
        for j in range(1, d):
            if d % j == 0:
                for r, number in result[j].items():
                    residual[r*(d//j) % width] -= j*number
        assert all(x >= 0 and x % d == 0 for x in residual.values())
        result.append(Counter({r: x//d for r, x in residual.items() if x}))
    return result


def factors(orbits, width):
    by_degree = [[] for _ in orbits]
    for d, record in enumerate(orbits[1:], 1):
        for r, number in record.items():
            power = 1
            while d*power < len(orbits):
                if number & power:
                    by_degree[d*power].append((r*power % width, power))
                power *= 2
    return by_degree


def expand(by_degree, width, mode):
    result = [1]+[0]*(len(by_degree)-1)
    for d, tokens in enumerate(by_degree[1:], 1):
        for r, power in tokens:
            if mode == "missing square" and d % 2 == r % 2 == 0:
                continue
            if mode == "low digit" and power > 1:
                continue
            for j in reversed(range(d, len(result))):
                result[j] ^= shift(result[j-d], r, width)
    return result


def marked(rows, n):
    width = 2*len(rows)
    output = [[0]*(n+1) for _ in range(2)]
    for source in range(len(rows)):
        for sign, (dest, exponent) in enumerate(rows[source]):
            active = {dest: 1 << exponent}
            for d in range(1, n+1):
                output[sign][d] ^= active.get(source, 0)
                nxt = Counter()
                for x, value in active.items():
                    for y, offset in rows[x]:
                        nxt[y] ^= shift(value, offset, width)
                active = nxt
    return output


def transfer(words, h):
    width = 2 << h
    n = len(words)-1
    tokens = factors(primitive(words, width), width)
    actual = determinant(graph(h))
    actual = (actual+[0]*n)[:n+1]
    assert expand(tokens, width, "all") == actual
    odd = sum(1 << i for i in range(1, width, 2))
    bad = []
    for mode in ("missing square", "low digit"):
        trial = expand(tokens, width, mode)
        bad.append(sum(((trial[j] ^ actual[j]) & ~odd).bit_count() for j in range(1, n+1, 2)))
    minus, plus = marked(mobius(h), n)
    for d in range(1, n+1):
        u = v = 0
        for j in range(1, d+1):
            u ^= mult(plus[j], actual[d-j], width)
            v ^= mult(minus[j], actual[d-j], width)
        assert u == actual[d] & odd
        assert u ^ v == (actual[d] if d % 2 else 0)
    print("Depth, determinant and marked slots, dropped even-even and high-digit errors",
          h, n*width, 2*n*width, *bad)
    return tokens, actual, bad


def roots_of_label(d, r, scale, width):
    modulus = 4*width
    label = target(pow(5, r, modulus), d, modulus)
    roots = [1]
    step = 2
    while step < modulus:
        roots = [x+b for x in roots for b in (0, step)
                 if (scale*(x+b)**2-label) % (2*step) == 0]
        step *= 2
    bound = isqrt(((4 << d)-1)//scale)
    for root in roots:
        yield from range(root, bound+1, modulus)


def preimages(a, r, width):
    g = gcd(a, width)
    if r % g == 0:
        step = width//g
        start = (r//g)*pow(a//g, -1, step) % step
        yield from range(start, width, step)


def direct_queries(counts, width):
    @cache
    def orbit(d, r):
        total = 0
        for scale in (1, 5):
            for y in roots_of_label(d, r, scale, width):
                delta = scale*((4 << d)-scale*y*y)
                total += multiplicity(delta, counts)//2
        for j in range(1, d):
            if d % j == 0:
                total -= sum(j*orbit(j, x) for x in preimages(d//j, r, width))
        assert total >= 0 and total % d == 0
        return total//d

    @cache
    def high(d, r):
        parity = 0
        power = 1
        while d % power == 0:
            for x in preimages(power, r, width):
                parity ^= bool(orbit(d//power, x) & power)
            power *= 2
        return parity

    return high


def partitions(n, maximum):
    if n == 0:
        yield ()
    for d in range(min(n, maximum), 0, -1):
        for tail in partitions(n-d, d):
            yield (d,)+tail


def selections(parts, tokens, width):
    if not parts:
        yield 0, -1, -1
        return
    for residue, first, last in selections(parts[1:], tokens, width):
        for index, (r, _) in enumerate(tokens[parts[0]]):
            if len(parts) > 1 and parts[0] == parts[1] and index >= first:
                break
            yield (r+residue) % width, index, index if last < 0 else last


def single(n, r, width, tokens, high):
    bit = 0
    for parts in partitions(n, n):
        if 2*parts[0] > n:
            for s, _, _ in selections(parts[1:], tokens, width):
                bit ^= high(parts[0], (r-s) % width)
            continue
        cut = 1
        while 3*sum(parts[:cut]) < n:
            cut += 1
        left = sorted((last, s) for s, _, last in selections(parts[:cut], tokens, width))
        right = sorted((first, s) for s, first, _ in selections(parts[cut:], tokens, width))
        by_slot = Counter()
        i = 0
        for first, s in right:
            while i < len(left) and (parts[cut-1] != parts[cut] or left[i][0] < first):
                by_slot[left[i][1]] ^= 1
                i += 1
            bit ^= by_slot[(r-s) % width]
    return bit


if __name__ == "__main__":
    counts = reduced_counts(5*(4 << 15))
    words = [Counter()]
    for start, stop in ((1, 11), (12, 15)):
        labels = failures = 0
        for d in range(start, stop+1):
            record, size, missed = arithmetic(d, counts)
            words.append(record)
            labels += size
            failures += missed
        print("Lengths, labels, unstripped failures", start, stop, labels, failures)
        assert failures
    compare_words(words)
    print("Reflection checks, familiar and fresh",
          sum(reflected(k) for k in range(1, 7)), sum(reflected(k) for k in (7, 8)))
    for h in range(2, 7):
        tokens, actual, bad = transfer(words, h)
    assert all(bad)
    high = direct_queries(counts, 128)
    checks = ones = 0
    for n in (9, 11, 13, 15):
        for r in range(0, 128, 2):
            bit = single(n, r, 128, tokens, high)
            assert bit == actual[n] >> r & 1
            checks += 1
            ones += bit
    print("Single-address joins, ones", checks, ones)
