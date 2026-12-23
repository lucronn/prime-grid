"""Signed power-of-two norm descent, Boolean moments and target-scale boundaries."""

from collections import Counter
from math import isqrt, prod

from flint import fmpz

from quadratic_line_radius_strip_singular_grid_order import L, seed, trace
from quadratic_line_radius_strip_singular_hecke import divisor_mark


def paths(k):
    """Use A=a/2. Keep signs through the lifts, counting words without sorting."""
    states = [(1, 3, 1)]
    for _ in range(k-1):
        states = [(b, 3*c+2*sign*A, c-2*sign*A)
                  for sign in (1, -1) for A, b, c in states]
    return [(b+2*sign*A, b-2*sign*A, c)
            for sign in (1, -1) for A, b, c in states]


def direct(k):
    center = 2**(2*k+3)
    for w in range(1, isqrt(center)+1, 2):
        if w % 3 == 0:
            continue
        value = center-w*w
        for y in range(1, isqrt(value//6)+1, 2):
            x = isqrt(value-6*y*y)
            if x*x+6*y*y == value:
                yield w, x, y


def coefficients(values):
    coeffs = list(values)
    for i in range(len(coeffs).bit_length()-1):
        mask = 1 << i
        for j in range(len(coeffs)):
            if j & mask:
                coeffs[j] -= coeffs[j ^ mask]
    return coeffs


def valuation(value):
    return (value & -value).bit_length()-1


def moments(ts, k):
    answer = 0
    for j in range(k+2):
        if sum(t & j == j for t in ts) % 2:
            answer |= 1 << j
    return answer


def small():
    stats = Counter()
    for k in range(1, 15):
        triples = paths(k)
        ts = [(w*w-1)//8 for w, _, _ in triples]
        assert moments(ts, k) == (1 << k)*(1+2*(k % 2))
        assert moments(ts[:2**(k-1)], k-1) % 2**k == 1 << (k-1)
        stats['paths'] += len(triples)
        if k <= 10:
            positive = {(abs(w), abs(x), abs(y)) for w, x, y in triples}
            assert len(positive) == 2**k and positive == set(direct(k))
            stats['direct'] += len(positive)
            for values, shift in (([w for w, _, _ in triples], 0), (ts, 2)):
                for index, coeff in enumerate(coefficients(values)[1:], 1):
                    degree = index.bit_count()
                    if degree == 1:
                        assert valuation(coeff) == 2-shift
                        stats['linear'] += 1
                    assert not coeff or valuation(coeff) >= 2*degree-shift
                    stats['coefficients'] += 1
        for s in range(4, 7):
            R = 1 << (s-3)
            parities = Counter(t % R for t in ts)
            odd = {t for t, count in parities.items() if count % 2}
            if k >= R:
                assert not odd
            elif k == R-1:
                assert odd == set(range(R))
            elif k == R-2:
                assert odd == set(range(0, R, 2))
            else:
                assert odd
            stats['tables'] += 1
        if k in (7, 10, 14):
            center = 2**(2*k+3)
            labels = Counter(center-w*w for w, _, _ in triples)
            counts = Counter()
            for n, reps in labels.items():
                bit = divisor_mark(n)
                assert reps % 2 == bit
                if fmpz(n).is_prime():
                    kind = 'prime'
                elif bit:
                    kind = 'marked composite'
                else:
                    kind = 'unmarked'
                counts[kind] += reps
            print('k, unique labels, paths by type', k, len(labels), dict(counts))
    print('Tree controls', dict(stats))


def endpoints():
    """Independent finite check for the unit series coefficient."""
    def step(v, sign):
        A, b, c = v
        return b, (3*c+2*sign*A) % 16, (c-2*sign*A) % 16

    left = right = (1, 3, 1)
    seen = set()
    k = 1
    while (left, right, k % 4) not in seen:
        seen.add((left, right, k % 4))
        t0 = ((left[1]+2*left[0])**2-1)//8
        t1 = ((right[1]-2*right[0])**2-1)//8
        assert (t0+t1-k) % 4 == 2*(k % 2)
        left, right = step(left, 1), step(right, -1)
        k += 1
    print('Endpoint states, repeated state', len(seen), left, right, k % 4)


def raised_depths():
    seeds = {d: seed(d) for d in (29, 31)}
    for s, primes in [(30, [11455097, 11455109, 11455121]),
                      (31, [22910003, 22910011, 22910039])]:
        R = 1 << (s-3)
        D = 1 << s
        for q in primes:
            parity = set()
            for d in seeds:
                assert R <= (q*d-1)//2 < 2*R
                inverse = pow(d, -1, R)
                classes = []
                for w in seeds[d]:
                    lifted = trace(w, d, q, D)**2 % D
                    assert lifted == (pow(w, 2*q, D)-q*2**(d+1)) % D
                    classes.append(pow(lifted, inverse, D))
                assert len(classes) == len(set(classes))
                parity ^= set(classes)
            print('Depth, q, forced, minus-one, sibling', s, q, len(parity),
                  1 in parity, 1+D//2 in parity)
            assert (1 in parity) == (s == 30)
            assert 1+D//2 in parity or s == 30
    for s in (31, 32, 33):
        R = 1 << (s-3)
        lower, upper = 2*R-3, 2*R-1
        print('Depth, near-critical heights, size margin, upper prime',
              s, lower, upper, 2*lower-upper+2-2*L, fmpz(upper).is_prime())
        assert (2*lower-upper+2 > 2*L) == (s >= 32)
        for height in (lower+2, upper+2):
            a = (height+6)//3
            p, z = height-a-1, a-2
            fixed = 2*(2*p+z)*.0066899224
            print('Height, proof bits, proof plus replay days', height, a,
                  fixed/86400, (fixed+(8*p+3*z)*.001)/86400)


def minus_one():
    primes = []
    q = (2*L+4096)//59
    while len(primes) < 3:
        q += 1
        if q % 24 != 7 and all(q % p for p in range(2, isqrt(q)+1)):
            primes.append(q)
    print('Three new primes', primes)
    for d in (31, 37, 41, 43, 47, 53, 59, 61, 67):
        center = 1 << (d+2)
        marks = 0
        for j in range(1+isqrt(center)//2**30):
            for w in (j*2**30-1, j*2**30+1):
                if not (0 < w and w*w < center and w % 3):
                    continue
                n = center-w*w
                marks += divisor_mark(n)
                if d in (59, 61):
                    factors = fmpz(n).factor()
                    assert all(p.is_prime() for p, _ in factors)
                    assert n == prod(int(p)**e for p, e in factors)
                    assert (prod(e+1 for _, e in factors)//2) % 2 == divisor_mark(n)
                    print('Seed, W, factorization', d, w, factors)
        print('Seed, marks at minus one', d, marks)
        if d not in (59, 61):
            continue
        assert marks == (d == 59)
        low, high = d*primes[0], d*primes[-1]
        assert 2*low-high+2 > 2*L
        assert (low-1)//2 >= 2**28 and (high-1)//2 < 2**29
        H = high+2
        a = (H+6)//3
        assert 3*a-3 > H and a > primes[-1]+2
        p, z = H-a-1, a-2
        fixed = 2*(2*p+z)*.0066899224
        print('d, min n, H, a, supply floor, proof days low and high',
              d, low, H, a, (low+2)//2-a-2, fixed/86400, (fixed+(8*p+3*z)*.001)/86400)


if __name__ == '__main__':
    small()
    endpoints()
    raised_depths()
    minus_one()
