"""Independent joint range check for the public fourth-power prime grid.

The result applies to independent midpoint draws on the all-half input and
uniform centered coefficient recovery. The census gives upper bounds on
supply before deeper screens. No assumption of independent coefficients.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, isqrt, prod
from mmap import ACCESS_READ, mmap
from pathlib import Path
from sys import byteorder

N = 1 << 21
M = N//2
BUDGET = F(2, 10**11)
LIVE = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"


def center():
    """Enclose the central mass at 2k fair trials by sequential rounding."""
    # The same mass occurs at the positive mode on 2k-1 trials.
    scale = 1 << 128
    lo = hi = scale
    for j in range(1, M//2+1):
        lo = lo*(2*j-1)//(2*j)
        hi = hi-(hi//(2*j))  # ceil(hi*(2j-1)/(2j))
    assert 0 < lo <= hi < scale
    return scale, lo, hi


def tail(d, trials, initial):
    """Two-sided probability for a sum of independent fair signs."""
    assert trials in (M-1, M) and 0 < d <= 9000
    scale, lo, hi = initial
    begin = (trials+1)//2
    lower = upper = 0
    end = begin+6000
    for j in range(begin, end+1):
        if 2*j-trials >= d:
            lower += lo
            upper += hi
        # The ratio from j to j+1 decreases with j, so the final ratio
        # also gives a geometric upper envelope for all omitted masses.
        num, den = trials-j, j+1
        lo = lo*num//den
        hi = (hi*num+den-1)//den
    omitted = F(hi*den, den-num)
    return F(2*lower, scale), 2*(upper+omitted)/scale


def pair_sum(d):
    """Upper bound on the sum over unordered pairs of exceedance events."""
    # Distinct index matchings have no common edge. Their union consists
    # of paths and alternating cycles, the latter of length at least four.
    # In the product of (1 + edge_sign*s_i*s_j*tanh(t)), the only edge
    # subsets with nonzero expectation are unions of complete cycles.
    # At most M/2 cycles occur. With cosh(t) <= exp(t^2/2) and tanh(t)<=t
    # the joint MGF in every quadrant is <= exp(M*t^2 + M*t^4/2).
    t = F(d, M)
    exponent = 2*d*t-M*t**2-M*t**4/2
    assert exponent > 0
    # A positive partial Taylor sum bounds exp(exponent) from below.
    term = total = F(1)
    for i in range(1, 161):
        term *= exponent/i
        total += term
    return 4*comb(N, 2)/total


def guard():
    # For C even the all-half input has digits x_i = C*s_i/2 + e_i
    # where |e_i|<=1 and the midpoint rule gives independent fair s_i.
    # The normalised signed square differs from the sign square divided
    # by four by at most N*(1/C + 1/C^2). Opposite diagonal wraps cancel
    # at even indices. Every undirected edge occurs twice, leaving the
    # sum of M (odd indices) or M-1 (even indices) signed edges over two.
    assert N*F(2, 1 << 158) < F(1, 1 << 100)
    initial = center()
    for d in (8785, 8786):
        odd = tail(d, M, initial)
        even = tail(d, M-1, initial)
        lower = M*(odd[0]+even[0])
        upper = M*(odd[1]+even[1])
        pairs = pair_sum(d)
        assert pairs < F(957, 10**22)
        if d == 8785:
            assert lower-pairs > F(201287917, 10**19) > BUDGET
        else:
            assert upper < F(199587, 10**16) < BUDGET
        print("Threshold, union lower and upper, pair debit ceiling",
              d, float(lower-pairs), float(upper), float(pairs))
    # At d=8785 the normalized magnitude exceeds 4392.5-2^-100.
    # Even an additional C^2 in total allowance preserves the exclusion
    # for a normalized radius of 4391. Larger margins need repricing.
    return 4392


def matching(n, index):
    return [(i, j, 1 if i+j < n else -1) for i, j in combinations(range(n), 2)
            if (i+j) % n == index]


def moment(n, edges):
    """Exact sum over sign vectors of 2^(number of edges + signed sum)."""
    graph = [{} for _ in range(n)]
    for i, j, sign in edges:
        assert j not in graph[i]
        graph[i][j] = graph[j][i] = sign
    assert max(map(len, graph)) <= 2
    # At t=log(2), each doubled edge weight is (5+3*sign*s_i*s_j)/2.
    value = 1 << (n-len(edges))
    unseen = set(range(n))
    while unseen:
        stack = [unseen.pop()]
        size = length = 0
        orientation = 1
        while stack:
            i = stack.pop()
            size += 1
            for j, sign in graph[i].items():
                if i < j:
                    length += 1
                    orientation *= sign
                if j in unseen:
                    unseen.remove(j)
                    stack.append(j)
        if length == size:
            assert length >= 4 and length % 2 == 0
            value *= 5**length+orientation*3**length
        else:
            assert length == size-1
            value *= 5**length
    return value


def small(n):
    """Compare ordered convolution, matchings and all four joint MGFs."""
    match = [matching(n, j) for j in range(n)]
    outcomes = []
    for signs in product((-1, 1), repeat=n):
        raw = [0]*n
        for i, x in enumerate(signs):
            for j, y in enumerate(signs):
                raw[(i+j) % n] += x*y if i+j < n else -x*y
        row = [sum(sign*signs[i]*signs[j] for i, j, sign in edges) for edges in match]
        assert raw == [2*v for v in row]
        outcomes.append(row)

    for index, edges in enumerate(match):
        k = len(edges)
        assert k == n//2-1+(index % 2)
        counts = [0]*(k+1)
        for row in outcomes:
            counts[(row[index]+k)//2] += 1
        assert counts == [comb(k, j) << (n-k) for j in range(k+1)]

    dependent = 0
    for a, b in combinations(range(n), 2):
        terms = len(match[a])+len(match[b])
        for u, v in product((-1, 1), repeat=2):
            edges = [(i, j, sign*u) for i, j, sign in match[a]]
            edges.extend((i, j, sign*v) for i, j, sign in match[b])
            actual = sum(1 << (terms+u*row[a]+v*row[b]) for row in outcomes)
            assert actual == moment(n, edges)
            dependent += actual != (5**terms << (n-terms))
    assert dependent
    print("Ring, sign vectors, coefficients, joint MGFs, differing from independence",
          n, len(outcomes), n*len(outcomes), 4*comb(n, 2), dependent)


def largest(cap, count):
    """Trial division over the descending progression of eligible moduli."""
    primes = []
    step = N//4
    for k in range((cap-1)//step, 0, -1):
        q = k*step+1
        if all(q % j for j in range(3, isqrt(q)+1, 2)):
            primes.append(q)
            if len(primes) == count:
                return prod(primes)
    raise ValueError("too few progressions")


def supply(live, radius):
    assert len(live) == 4_093_353 and 4*live[0]**4 > 1 << 158
    # A centered lift with free parity and b further bits has halfwidth
    # (2^b)*P. A candidate with C=4*z^4 must have 16*radius*z^8 < 2^b*P.
    for cap, start in ((1_103_626_241, 28), (2**31-1, 19), (2**32-1, 9)):
        p = largest(cap, 10)
        for b in range(start, start+3):
            counts = []
            for limit in (3432, radius, radius-1, 5450):
                ceiling = (p << b)-1
                last = isqrt(isqrt(isqrt(ceiling//(16*limit))))
                assert 16*limit*last**8 <= ceiling < 16*limit*(last+1)**8
                counts.append(bisect_right(live, last))
            if b == start:
                assert counts[1] == counts[2] == 0
            elif b == start+1:
                assert counts[1:3] == {
                    1_103_626_241: [806_230, 807_940],
                    2**31-1: [4_032_268, 4_032_794],
                    2**32-1: [4_093_353, 4_093_353],
                }[cap]
            print("Cap, extra bits, counts at 3432, 4392, 4391, 5450", cap, b, *counts)


def allocation(live):
    """Check the sharp capacity and fixed-position bounds by rational arithmetic."""
    initial = center()
    ten = largest(1_103_626_241, 10)
    eleven = largest(1_103_626_241, 11)
    # The even-only threshold must be tested separately. A square's
    # odd-index parity is automatically zero even without stored bits.
    for d in (8703, 8705):
        lo, hi = tail(d, M-1, initial)
        if d == 8703:
            assert M*lo-pair_sum(d)*F(comb(M, 2), comb(N, 2)) > BUDGET
        else:
            assert M*hi < BUDGET

    for period, d, expected in ((ten << 30, 8785, 805_381), (ten << 30, 8783, 807_084),
                                (eleven, 8785, 669_469), (eleven, 8703, 736_019)):
        ratio = period/(F(d) - F(1, 1 << 99))
        last = isqrt(isqrt(isqrt((ratio.numerator-1)//(16*ratio.denominator))))
        assert bisect_right(live, last) == expected
        print("Boundary", d, last, expected)

    rows = ((1, ten << 29, 0), (1_521_343, ten << 30, 7542),
            (1_548_532, ten << 30, 6348), (1_521_343, eleven, 2351),
            (1_548_532, eleven, 1985))
    for rank, period, count in rows:
        c = 4*live[rank-1]**4
        d = (period+2*N*(c+1))//c**2+1
        masses = [tail(d, M-1, initial)]
        if period != eleven:
            masses.append(tail(d, M, initial))
        lower = min(x for x, _ in masses)
        upper = min(y for _, y in masses)
        pair = pair_sum(d)/comb(N, 2)
        assert count*upper < BUDGET < (count+1)*lower-comb(count+1, 2)*pair
        print("Rank, threshold, maximum cheap positions", rank, d, count)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="public 40-bit sorted live.bin")
    args = parser.parse_args()
    for n in (4, 8, 12):
        small(n)
    radius = guard()
    with args.live.open("rb") as source, mmap(source.fileno(), 0, access=ACCESS_READ) as image:
        assert byteorder == "little" and sha256(image).hexdigest() == LIVE
        with memoryview(image).cast("Q") as live:
            supply(live, radius)
            allocation(live)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    main()
