"""Check a Gaussian row projection and the unsieved parity decoder."""

from collections import Counter
from decimal import Decimal as D, getcontext
from math import isqrt
from random import Random

from flint import fmpz

from pell import floor_sum
from prime_norm_window_resolvent import (
    DIGIT_CAP, DIGIT_LOSS, EXPONENT, G, GRH_RATE, HEIGHT, LAMBDA,
    LN2, LOSS, SQUARES, UPPER, YEAR, v2,
)


getcontext().prec = 58
ALPHA = D(".096623")
MIXED = D("1.0966231")


def row(v, modulus):
    # Newton doubling for 4s²+s+v² = 0 modulo a power of two.
    root, current = 0, 1
    while current < modulus:
        current = min(modulus, max(2, current**2))
        error = 4*root**2+root+v*v
        root = (root-error*pow(8*root+1, -1, current)) % current
    carry, remainder = divmod(4*root**2+root+v*v, modulus)
    assert remainder == 0
    alpha = 1+8*root
    return alpha, carry, pow(alpha, -1, modulus)


def line_sites(c, t, modulus, h):
    width = 8*h
    assert 2*width**2 < modulus

    def count(n):
        return (floor_sum(n, modulus, t, c+4*h)
                -floor_sum(n, modulus, t, c-4*h))

    def point(rank):
        low, high = 0, width
        while high-low > 1:
            mid = (low+high)//2
            if count(mid) <= rank:
                low = mid
            else:
                high = mid
        k = (c+t*low+4*h) % modulus-4*h
        assert -4*h <= k < 4*h
        return k, low

    total = count(width)
    if not total:
        return 0, None, None
    first = point(0)
    if total == 1:
        return 1, first, (0, 0)
    second = point(1)
    return total, first, (second[0]-first[0], second[1]-first[1])


def roots(a, b, c, length):
    if a == 0:
        assert length == 1 and b == 0
        return {0} if c == 0 else set()
    disc = b*b-4*a*c
    if disc < 0 or isqrt(disc)**2 != disc:
        return set()
    result = set()
    for delta in (-isqrt(disc), isqrt(disc)):
        rank, rem = divmod(-b+delta, 2*a)
        if not rem and 0 <= rank < length:
            result.add(rank)
    return result


def solve(v, data, label, x, modulus, h):
    alpha, carry, inverse = data
    c = inverse*(3+6*x-carry) % modulus
    t = -2*v*inverse % modulus
    total, first, delta = line_sites(c, t, modulus, h)
    if not total:
        return 0, set()
    a = alpha+8*modulus*first[0]
    b = 4*(v+modulus*first[1])
    da, db = 8*modulus*delta[0], 4*modulus*delta[1]
    ranks = roots(da**2+db**2, 2*(a*da+b*db), a*a+b*b-label, total)
    return total, {(a+i*da, b+i*db) for i in ranks if b+i*db > 0}


def representations(label):
    expected = 1
    for p, e in fmpz(label).factor():
        if p % 4 == 1:
            expected *= e+1
        elif e % 2:
            return 0
    return expected//2


def compare_rows():
    rng = Random(250)
    stats = Counter()
    for d, loss in ((14, 1), (15, 1), (17, 2)):
        modulus, h = 2**(d-4), 2**loss
        lim = 2**(d+2*loss-3)
        data = [row(v, modulus) for v in range(modulus)]
        permutation = [v*values[2] % modulus for v, values in enumerate(data)]
        assert len(set(permutation)) == modulus
        for i in range(1, modulus):
            j = rng.randrange(i)
            assert v2(permutation[i]-permutation[j]) == v2(i-j)
            stats["bit tests"] += 1
        planted = {14: 3583, 15: 12628, 17: 94206}[d]
        for x in (0, 1, lim-1, rng.randrange(lim), planted):
            label = 2**(2*(d+loss))+(3+6*x)*2**d+1
            points = set()
            for v, values in enumerate(data):
                count, actual = solve(v, values, label, x, modulus, h)
                points.update(actual)
                stats["rows"] += 1
                stats["loose"] += count != len(actual)
                stats["integer sites"] += len(actual)
            assert len(points) == representations(label)
            for a, b in points:
                assert a % 8 == 1 and b > 0 and b % 4 == 0 and a*a+b*b == label
                stats["planted negative" if x == planted else "original negative"] += a < 0
            stats["labels"] += 1

        # Force both endpoints and multiple-site lines, then compare every occupied site.
        for v in (0, 1, 2, modulus//2, modulus-1, *rng.sample(range(3, modulus-1), 32)):
            t = -2*permutation[v] % modulus
            by_intercept = {}
            for j in range(8*h):
                for k in range(-4*h, 4*h):
                    by_intercept.setdefault((k-t*j) % modulus, []).append((k, j))
            for c, sites in by_intercept.items():
                total, first, delta = line_sites(c, t, modulus, h)
                assert total == len(sites)
                assert sites == [(first[0]+i*delta[0], first[1]+i*delta[1]) for i in range(total)]
                stats["planted lines"] += 1
                stats["long lines"] += total > 2
    assert roots(1, -4, 4, 4) == {2} and roots(1, -3, 2, 3) == {1, 2}
    assert not roots(1, -4, 4, 2)
    print("projection", dict(stats))
    assert stats["loose"] and stats["planted negative"] and stats["long lines"]


def small_minor():
    modulus, h, depth = 1024, 2, 16384
    space = depth*h*h//8
    base = (depth*h)**2
    offsets = (0, 3)
    anchors = (0, 17, 117, 517)
    targets = {(3+6*(start+offset)) % modulus: (start, offset)
               for start in anchors for offset in offsets}
    assert len(targets) == 2*len(anchors)
    counts = Counter()
    witnesses = {}
    repeated = 0
    for v in range(modulus):
        alpha = row(v, modulus)[0]
        low = Counter()
        hits = []
        for j in range(8*h):
            b = 4*(v+modulus*j)
            for k in range(-4*h, 4*h):
                a = alpha+8*modulus*k
                y = (a*a+b*b-1)//depth
                match = targets.get(y % modulus)
                if match is None:
                    continue
                start, offset = match
                low[start] += 1
                x, rem = divmod(y-depth*h*h-3, 6)
                if not rem and 0 <= x < space and b > 0:
                    anchor = (x-offset) % space
                    if anchor % modulus == start:
                        counts[anchor] += 1
                        hits.append(anchor)
        repeated += sum(count > 1 for count in low.values())
        for anchor in hits:
            if low[anchor % modulus] == 1:
                witnesses.setdefault(anchor, v)
    ranks = []
    for start in anchors:
        rows = []
        for anchor in range(start, space, modulus):
            expected = sum(representations(base+depth*(3+6*((anchor+i) % space))+1)
                           for i in offsets)
            assert counts[anchor] == expected
            if anchor in witnesses:
                rows.append(witnesses[anchor])
        assert len(set(rows)) == len(rows)
        ranks.append(len(rows))
    assert repeated and max(ranks) > 1
    print("minor sizes, repeated low rows", ranks, repeated)


def bound_checks():
    pi_upper = D("3.14159265358979323847")
    prime = 3/((HEIGHT-1-120)*LN2)
    error = D(2)**-142*(1+60*LN2)
    extra = (pi_upper**2/9-1)*prime + error+D(2)**-60+D(2)**-171
    assert extra/GRH_RATE < ALPHA
    assert UPPER/GRH_RATE < D("1.000000004")
    assert UPPER*(UPPER+extra)/GRH_RATE**2 < MIXED
    assert UPPER**2/GRH_RATE**2 < D("1.0000001")
    m = EXPONENT-LAMBDA-4
    assert G-m == 351 and 2*(8*2**LAMBDA)**2 < 2**m
    assert (16*2**LAMBDA)*(32*2**LAMBDA) == 2**359
    assert 359+356+1+26 < 744 and 712+52+23+1 < 790
    assert 790-m < -1000 and 26+260-351 == -65
    print("extra/prime, prime ratio, log2 rows", float(extra/GRH_RATE), float(UPPER/GRH_RATE), m)


def selected(mask, blocks):
    lo, size = 0, blocks
    while size > 1:
        size //= 2
        if ((mask >> lo) & (2**size-1)).bit_count() % 2 == 0:
            lo += size
    return lo


def parity_checks():
    total, odd = 0, 0
    for mask in range(2**16):
        chosen = selected(mask, 16)
        parity = mask >> chosen & 1
        groups = [(mask >> begin) & (2**width-1)
                  for begin, width in ((0, 8), (8, 4), (12, 2), (14, 1), (15, 1))]
        assert parity == any(group.bit_count() % 2 for group in groups)
        odd += parity
        total += 1
    assert odd == 63_488
    print("block masks, selected odd", total, odd)


def probability(n, blocks):
    z = n*GRH_RATE
    good, bad = z-MIXED*z*z, ALPHA*z
    q = good+bad
    x = 1-2*q
    chance = 1-(1-q)*(1-x**blocks)/(2*blocks*q)
    return good*chance/q-LOSS-DIGIT_LOSS


def verify_crossing():
    for blocks in (8, 16):
        n = 2**26//blocks
        z = n*GRH_RATE
        qmax = z*(1+ALPHA)-MIXED*z*z+4*D("1.0000001")*z*z/6
        x = 1-2*qmax
        derivative = sum(j*x**(j-1) for j in range(1, blocks+1))
        derivative += sum(j*x**(j-1) for j in range(1, blocks))
        derivative /= blocks
        assert 4*derivative > blocks
        assert 1+ALPHA-2*MIXED*z > D(".85")
        assert (1-MIXED*z)/(1+ALPHA-MIXED*z) > D(".89")
        assert MIXED*ALPHA/(1+ALPHA-MIXED*z)**2 < D(".12")
        print("blocks, max q, H' lower, full", blocks, float(qmax), float(derivative),
              float(probability(n, blocks)))
    first = 4_165_619
    before, after = [probability(n, 16) for n in (first-1, first)]
    assert before < D(".5") <= after
    assert 2**25*UPPER < D(".437176")
    print("first, total, before/after", first, first*16, float(before), float(after))
    for n in (first, 2**22):
        raw_bytes = 32*G//8
        bills = 16*(4660+80)+1+D(".0010003")*16*n
        remaining = YEAR-75*86400-bills-2*(SQUARES+1)-D(".005")*DIGIT_CAP
        print("bytes, remaining, seconds per input", raw_bytes, float(remaining), float(remaining/(16*n)))


if __name__ == "__main__":
    bound_checks()
    parity_checks()
    verify_crossing()
    compare_rows()
    small_minor()

