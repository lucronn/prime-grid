"""Recover a member of an unknown singleton or pair from short norm sums."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

import prime_norm_window_wheel_annihilator as masks
import prime_norm_window_wheel_offsetmask as offset
import prime_norm_window_wheel_repack as repack


K = 113818
Q = 131071
ROOTS = (0, 2, 4, 8, 16, 32, 64, 128)
COEFF = masks.coefficients(ROOTS)
SCALE = pow(prod(1-a for a in ROOTS), -1, 2**36)


def constants(coeff):
    c0, c1, c2, c3, c4, c5, c6, c7, c8 = coeff
    assert c7 % 2 == 0 and c8 == 1
    a = c7//2
    b = (c6-a*a-1)//2
    assert c6 == 2*b+1+a*a
    linear = c5-a*(2*b+1)
    constant = c4-a*linear-b*(b+1)
    u = c3-a*constant-b*linear
    v = linear-u
    return a, b, u, v, constant, c2-b*constant-u*v, c1-u*constant, c0


PARAMS = constants(COEFF)


def octic(x):
    a, b, u, v, constant, r2, r1, r0 = PARAMS
    y = x*x
    z = y*(y+a*x)
    return (z+b*y+u*x)*(z+(b+1)*y+v*x+constant)+r2*y+r1*x+r0


def polynomial_tests():
    print("octic", COEFF, PARAMS, SCALE)
    assert repack.denominators(ROOTS) == 28
    assert repack.denominators(ROOTS+(256,)) == 36
    inputs = [*range(-128, 257), *(2**i for i in range(1, 75))]
    for x in inputs:
        assert octic(x) == prod(x-a for a in ROOTS)
        assert octic(x) % 2**36 == octic(x % 2**36) % 2**36
    assert repack.valuation(octic(256)) == 36
    assert SCALE*octic(1) % 2**36 == 1
    assert all(octic(2**i) % 2**36 == 0 for i in range(1, 75))
    for roots, width in (((0, 2), 3), ((2, 4, 8, 16), 10), (masks.SIX, 20), (ROOTS, 36)):
        scale = pow(prod(1-a for a in roots), -1, 2**width)
        for x in (0, 1, *(2**i for i in range(1, 75))):
            assert scale*prod(x-a for a in roots) % 2**width == (x == 1)
    print("signed and powers", len(inputs), "orders", [repack.valuation(octic(3*2**i))
                                                       for i in range(1, 7)])
    for start, stop in ((257, 769), (2048, 3072)):
        tally = Counter()
        for j in range(start, stop):
            n = 17+72*j
            if gcd(n, 5*7*11*13) != 1:
                continue
            prime = all(n%p for p in range(2, isqrt(n)+1))
            square = any(n%(p*p) == 0 for p in range(2, isqrt(n)+1))
            count = sum(isqrt(n-2*b*b)**2 == n-2*b*b for b in range(1, isqrt(n//2)+1))
            tally["live"] += 1
            tally["prime"] += prime
            tally["repeats"] += square
            for bits in (3, 10, 20, 35, 36):
                if bits == 3:
                    value = -count*(count-2)
                elif bits == 10:
                    value = repack.quartic(count)*pow(315, -1, 1024)
                elif bits == 20:
                    value = masks.sextic(masks.coefficients(masks.SIX), count)*masks.scale(masks.SIX)
                else:
                    value = octic(count)*SCALE
                if value % 2**bits != prime:
                    assert square and count
                    tally[bits] += 1
        print("direct norm controls", start, stop, dict(tally))
        assert tally["prime"] and tally["repeats"] and tally[36]


def moment(x):
    return x + 2**18*(x*x % Q)


def invert_moment(word, limit):
    squares, total = divmod(word, 2**18)
    root = pow((2*squares-total*total) % Q, (Q+1)//4, Q)
    x, y = sorted(((total-sign*root)*((Q+1)//2) % Q for sign in (1, -1)))
    if x == y or y > limit or moment(x)+moment(y) != word:
        return None
    return x, y


def sidon(q, generator, n):
    assert n < q-1 and all(q%d for d in range(2, isqrt(q)+1))
    tags = []
    power = 1
    for i in range(q-1):
        if i <= n:
            tags.append(i+(q-1)*((i+1-power) % q))
        power = power*generator % q
        assert (power == 1) == (i == q-2)
    assert tags[0] == 0
    return tags


def invert_sidon(tags, q, word):
    for i, value in enumerate(tags):
        j = (word-i) % (q-1)
        if i < j < len(tags) and value+tags[j] == word:
            return i, j
    return None


def bounds(n):
    r = isqrt(n)
    distinct = r*n-r*(r+1)//2-n
    length = distinct*(distinct+1)//(r*(r+1))
    assert length > 2**33
    assert (n+1)*(n-2) > 2**33
    print("no-wrap length floor", length, "support bits", (n+comb(n, 2)).bit_length())


def codes():
    tags = sidon(Q, 3, K)
    assert 2*max(tags) < 2**35
    assert 2*max(moment(i) for i in range(K+1)) < 2**36
    assert invert_sidon(tags, Q, 0) is None and invert_moment(1, K) is None
    assert invert_moment(moment(K+1), K) is None
    for sample in (range(192), range(K-191, K+1)):
        sums = set()
        for x, y in combinations(sample, 2):
            assert invert_moment(moment(x)+moment(y), K) == (x, y)
            word = tags[x]+tags[y]
            assert word not in sums and word
            sums.add(word)
        print("range", sample, "codes checked", len(sums))
    for x, y in ((0, K), (0, 1), (1, K), (K//2, K-1), (K-1, K)):
        assert invert_sidon(tags, Q, tags[x]+tags[y]) == (x, y)
        assert invert_moment(moment(x)+moment(y), K) == (x, y)
    # A triple can lose a proof. Removing the top square bit also breaks the code.
    alias = None
    seen = {}
    for x, y in combinations(range(640), 2):
        word = (moment(x)+moment(y)) % 2**35
        if word in seen:
            alias = seen[word], (x, y)
            break
        seen[word] = x, y
    print("truncation", alias)
    assert alias == ((0, 512), (255, 257))
    bounds(K)


def cuts(n, width, final):
    """Lengths of first reads on a blank path, flagging a terminal Sidon word."""
    maximum = 2**(width-1)
    while n:
        if final and width == 20 and n <= 468:
            yield n, True
            return
        size = min(maximum, n - n//3 if final else n)
        yield size, False
        n -= size


def components(size, word, odd):
    # Each tuple contains all participants in one possible support.
    if odd and word % 2:
        return [((word+1)//2,)] if 0 < word <= 2*size-1 else []
    total = word//2+1 if odd else word
    options = [(total,)] if not odd and 1 <= total <= size else []
    for i in range(max(1, total-size), (total+1)//2):
        options.append((i, total-i))
    return options


def read(size, hits, width):
    odd = width == 20
    word = sum(2*i-1 if odd else i for i in hits) % 2**width
    if not word:
        return None, 0, 1
    options = components(size, word, odd)
    if not options:
        return None, 0, 1
    reps = [row[0] for row in options]
    second = sum((2*i+1 if odd else i+1) for i, x in enumerate(reps[:-1])
                 if x in hits) % 2**width
    which = second//2 if odd else second-1
    if not second:
        return reps[-1], len(reps)-1, 1+int(len(reps) > 1)
    found = reps[which] if which < len(reps)-1 else None
    return found, len(reps)-1, 1+int(len(reps) > 1)


def terminal_read(tags, hits):
    word = sum(2*tags[i]+1 for i in hits) % 2**20
    if not word:
        return None
    if word % 2:
        return next((i for i in range(1, len(tags)) if tags[i] == word//2), None)
    pair = invert_sidon(tags, 479, (word-2)//2)
    return pair[1] if pair and pair[0] else None


def matching_tests():
    terminal = sidon(479, 13, 468)
    assert 4*max(terminal)+2 < 2**20
    words = set()
    for x, y in combinations(range(469), 2):
        hits = (x, y) if x else (y,)
        word = sum(2*terminal[i]+1 for i in hits)
        assert word not in words and 0 < word < 2**20
        words.add(word)
        if x in (0, 1, 233, 467):
            assert terminal_read(terminal, hits) in hits
    assert len(words) == comb(469, 2)
    for n in (K, 228724):
        assert 4*n-4 < 2**20
        for pair in ((1, n), (n-1, n), (9, 12)):
            assert read(n, pair, 20)[0] in pair
    for width, size in ((3, 4), (10, 512), (20, 193)):
        odd = width == 20
        table = {}
        for x, y in combinations(range(size+1), 2):
            support = (x, y) if x else (y,)
            word = sum(2*i-1 if odd else i for i in support)
            assert 0 < word < 2**width
            table.setdefault(word, set()).add(support)
        for word, options in table.items():
            assert set(components(size, word, odd)) == options
            assert sum(map(len, options)) == len(set().union(*options))
        print("matching", width, "size", size, "buckets", len(table),
              "worst extra", max(map(len, table.values()))-1)
    assert read(513, (511, 513), 10)[0] is None
    assert read(8, (1, 2, 3), 20)[0] == 5
    assert read(8, (1, 2), 20)[0] in (1, 2)
    # The last pair may be in the only nonempty block, or straddle blocks.
    checks = 0
    for width in (3, 10, 20):
        for size in range(1, 16):
            for count in range(3):
                for hits in combinations(range(1, 2*size+1), count):
                    spent = base = 0
                    result = None
                    for last in (False, True):
                        if result is not None:
                            break
                        for length, end in cuts(size, width, last):
                            local = [i-base for i in hits if base < i <= base+length]
                            if end:
                                found, extra = terminal_read(terminal[:length+1], local), 0
                            else:
                                found, extra, _ = read(length, local, width)
                            spent += length+extra
                            if found is not None:
                                result = found+base
                                break
                            base += length
                    assert spent <= 2*size
                    assert (result in hits) if hits else result is None
                    checks += 1
    print("two-panel paths", checks, "terminal pairs", comb(469, 2))


def mixtures():
    tests = wrong = 0
    # Conditional probabilities from histograms of 0..4 prime slots.
    laws = [row for row in product(range(4), repeat=5) if sum(row) == 3]
    for left, right in combinations(laws, 2):
        s = [F(row[1]+row[2], 3) for row in (left, right)]
        h = [1-F(row[0], 3) for row in (left, right)]
        for row, good in zip((left, right), s):
            assert good >= F(sum((i-comb(i, 2))*n for i, n in enumerate(row)), 3)
        if not sum(s):
            continue
        def continuation(p):
            return sum((1-p)**i for i in range(5))
        actual = sum(a*continuation(b) for a, b in zip(s, h))/2
        weighted = sum(a*b for a, b in zip(s, h))/sum(s)
        assert actual >= sum(s)*continuation(weighted)/2
        wrong += actual < sum(s)*continuation(sum(h)/2)/2
        tests += 1
    print("two-hit mixtures", tests, "overstated", wrong)
    assert wrong


def pair_coeff(g, b, pad, rate):
    a, d, x, y, base, extra = offset.coefficients(g, b, pad, rate, False, False)
    return a, d/2, x, y, base, extra


def grid():
    best = None
    for g in range(16, 257):
        for b in range(25, 41):
            cash = offset.cost(g, b, False, False)[0]
            if cash <= 0:
                continue
            for j, pad, rate in offset.geometry(g, b):
                coeff = pair_coeff(g, b, pad, rate)
                k = offset.cap(g, pad, coeff)
                if k:
                    cell = cash/(g*k), g, b, k, j, pad
                    if best is None or cell > best:
                        best = cell
    print("raw grid optimum", best)
    _, g, b, k, j, pad = best
    rate = next(r for i, m, r in offset.geometry(g, b) if (i, m) == (j, pad))
    coeff = pair_coeff(g, b, pad, rate)
    assert offset.net(g, k-1, coeff) < D(".5") < offset.net(g, k, coeff)
    return g, b, k, pad


def accounting(g, b, k, pad):
    cash, batch, other, tape, jobs = offset.cost(g, b, False, False)
    old = offset.cost(32, 36, False, False)[0]/(32*115728)
    year = offset.caps.YEAR
    rate = next(r for _, m, r in offset.geometry(g, b) if m == pad)
    coeff = pair_coeff(g, b, pad, rate)
    print("g b k M lower upper", g, b, k, pad,
          *[f"{offset.net(g, i, coeff):.15f}" for i in (k-1, k)])
    print("cash batch other tape jobs", cash, batch, other, tape, jobs)
    count = g*k
    for width in (36, 35, 20, 10, 3):
        if width > 20:
            parts = (k+Q-3)//(Q-2)
            replies, largest = g*parts, (k+parts-1)//parts
            assert largest <= Q-2
            if width == 35:
                tags = sidon(Q, 3, largest)
                assert invert_sidon(tags, Q, tags[-1]+tags[-2]) == (largest-1, largest)
            else:
                word = moment(largest)+moment(largest-1)
                assert invert_moment(word, largest) == (largest-1, largest)
        else:
            ordinary = list(cuts(k, width, False))
            final = list(cuts(k, width, True))
            largest = ordinary[0][0]
            replies = (g-1)*len(ordinary)+len(final)
            assert sum(n for n, _ in final) == k
            if width == 20:
                assert max(largest, final[0][0])*4 <= 2**width
                assert replies <= {16: 22, 32: 37}[g]
            if width == 10:
                assert replies < 7200
            available = k
            for n, end in final:
                available -= n
                extra = 0 if end else max(0, (n-1)//2)
                assert extra <= available
            assert final[-1][1] or final[-1][0] <= 2
            print("width", width, "ordinary, final lengths", len(ordinary),
                  len(final), final[-8:])
        # One public address table plus a separate terminal table, if used.
        table = largest+(468 if width == 20 else 0)
        transport = (count+table+replies)*((width+7)//8)
        setup = D(count+largest+table)/10**6 + D(transport)/repack.TRANSPORT
        spare = cash-old*count-setup
        saved = spare-replies
        print("precision replies overhead seconds/rank slowdown% saved % speed max s/reply",
              width, replies, f"{setup+replies:.6f}", f"{(cash-setup-replies)/count:.10f}",
              f"{100*saved/(old*count):.7f}", f"{saved:.4f}", f"{100*saved/year:.7f}",
              f"{year/(year-saved):.9f}", f"{spare/replies:.5f}")


if __name__ == "__main__":
    polynomial_tests()
    codes()
    matching_tests()
    mixtures()
    winner = grid()
    accounting(32, 36, K, 182495)
    if winner != (32, 36, K, 182495):
        accounting(*winner)
