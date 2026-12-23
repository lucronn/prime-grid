"""Join the prefix and tail of a binary walk at a prescribed scalar cost."""

from collections import Counter
from itertools import product
from math import isqrt

from gfn_theta_walk import fourth_power, multiply, paths, power, valuation


def theta(a, limit):
    bound = isqrt(limit//a)+1
    return {a*k*k+k: k for k in range(-bound, bound+1) if a*k*k+k <= limit}


def terms(exponents):
    return sum(1 << j for j in exponents)


def odd_squares(scale, limit):
    return terms(scale*x*x for x in range(1, isqrt(limit//scale)+1, 2))


def series(n, a, limit):
    mask = (1 << (limit+1))-1
    quarter = (1 << (limit//4+1))-1
    angles = theta(a, limit)
    base = terms(angles)
    # A power of two above the precision kills the entire positive part.
    order = 1 << limit.bit_length()
    inverse2 = power(base, (-2) % order, mask)
    odd = terms(i for i in theta(a//2, limit) if i % 2)
    w = multiply(odd, inverse2, mask)
    v = odd_squares(a//2, limit)
    step = multiply(w, v, mask)
    tails = [1]
    joined = [1]
    vc = wc_vc = 1
    for c in range(1, limit//(a-1)+1):
        # Sum the allowed children by a direct test on the complementary k.
        children = 0
        for child in range(min(c//2, len(tails)-1)+1):
            k = c-2*child
            if k & (n+4*child+k) == 0:
                children ^= tails[child]
        wc_vc = multiply(wc_vc, step, mask)
        joined.append(multiply(wc_vc, children, mask))
        if (a//2)*c <= limit//4:
            vc = multiply(vc, v, quarter)
            tails.append(fourth_power(multiply(vc, children, quarter)) & mask)
    return angles, joined


def formal():
    counts = Counter()
    limit = 2048
    mask = (1 << (limit+1))-1
    for r, n in product(range(2, 7), (1, 9, 17, 25, 33, 65, 81, 129, 257)):
        angles, joined = series(n, 1 << r, limit)
        multiplier = power(terms(angles), n-1, mask)
        classes = Counter()
        total = odd_class = 0
        for c, value in enumerate(joined):
            total ^= value
            if c:
                classes[valuation(c)] ^= value
            if c % 4 == 1:
                odd_class ^= value
        assert total == multiply(terms(angles), multiplier, mask)
        counts["whole coefficients"] += limit+1
        cutoff = valuation(n-1) if n > 1 else limit.bit_length()
        for t in range(limit.bit_length()):
            selected = terms(i for i, k in angles.items() if k and valuation(k) == t)
            difference = classes[t] ^ multiply(selected, multiplier, mask)
            if t < cutoff:
                assert not difference
                counts["valuation coefficients"] += limit+1
            else:
                counts["beyond cutoff changes"] += difference.bit_count()
        wrong = terms(i for i, k in angles.items() if k % 4 == 1)
        counts["mod four changes"] += (odd_class ^ multiply(wrong, multiplier, mask)).bit_count()
    assert counts["mod four changes"] and counts["beyond cutoff changes"]
    print("Formal joins", dict(counts))


def advance(prefix, weight, half, limit):
    """Exact parities of all prefix totals for each possible next state."""
    row = [0]*(limit//(4*weight)+1)
    mask = (1 << (limit+1))-1
    for c, values in enumerate(prefix):
        prices = (values << (weight*c)) & mask
        if not prices:
            continue
        choices = (half+c) & ((1 << (c//2).bit_length())-1)
        s = 0
        while s <= c//2:
            child = c//2-s
            if child < len(row):
                row[child] ^= prices
            if s == choices:
                break
            s = (s-choices) & choices
    return row


def exact_by_paths(prefix, costs, weight, target):
    result = 0
    for c, values in enumerate(prefix):
        if not values:
            continue
        possible = costs[c] & ((1 << (target//weight+1))-1)
        bit = 0
        while possible:
            first = possible & -possible
            bit ^= values >> (target-weight*(first.bit_length()-1)) & 1
            possible ^= first
        result |= bit << c
    return result


def matching(x, h, counts):
    n = x*x+1
    limit = (n-1)//8
    prefix = [1]*(limit+1)
    costs = paths(n, (n-1)//2)[0]
    for r in range(2, 2*h-1):
        a = 1 << r
        weight = 1 << (2*r-4)
        prefix = advance(prefix, weight, (n-1)//2, limit)
        index = x*x//(4*a)
        mask = (1 << (index+1))-1
        angles, joined = series(n, a, index)
        correction = power(terms(angles), (1-n) % (1 << index.bit_length()), mask)
        if index < (1 << (2*h))*(a-1):
            assert correction == 1 and joined == series(1, a, index)[1]
            counts["universal"] += 1
        for j in range((r+3)//2, h+1):
            stretch = 1 << (2*j-r-2)
            unary = odd_squares(stretch, index)
            factor = multiply(unary, correction, mask)
            actual = wrong = 0
            for c, term in enumerate(joined):
                actual |= (multiply(term, factor, mask) >> index) << c
                wrong |= (multiply(term, unary, mask) >> index) << c
            target = (x*x-4**j)//8
            expected = exact_by_paths(prefix, costs, 4*weight, target)
            assert actual == expected
            if x == 56 and r == j == 2:
                assert (actual ^ wrong) & (1 << 1)
            direct = 0
            for y in range(1, (x >> j)+1, 2):
                residual = n-((y*y) << (2*j))
                direct ^= isqrt(residual)**2 == residual
            assert actual.bit_count() % 2 == direct
            if j < h:
                t = 2*j-r-2
                assert all(valuation(c) == t for c in range(1, len(joined)) if actual >> c & 1)
            counts["rows"] += 1
            counts["cells"] += max(len(prefix), len(joined))
            counts["marked"] += actual.bit_count()
            counts["complete cancellations"] += bool(actual) and not direct
            counts["missing denominator"] += (actual ^ wrong).bit_count()


def check_targets():
    counts = Counter()
    for h, w in product(range(3, 9), (1, 3, 5, 7)):
        x = w << h
        if x <= 256:
            matching(x, h, counts)
    assert counts["complete cancellations"] and counts["marked"] and counts["missing denominator"]
    print("Exact target joins", dict(counts))


def physical():
    height = 333_192_839
    h = 100_663_296
    first = (height-2*h+2)//4+1
    for j in (first-1, first, 1 << 25):
        r = 2*j-2
        # 4A * 2^(2h) * (A-1) lies strictly between consecutive powers.
        top = 2*h+2*r+2
        assert (top > height) == (j >= first)
        print("j, threshold upper exponent, literal scan lower exponent", j, top,
              166_096_403-(r+1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    physical()
    formal()
    check_targets()
