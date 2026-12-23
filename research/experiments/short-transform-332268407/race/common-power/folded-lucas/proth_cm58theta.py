"""A single base-five norm coefficient for six CM levels."""

from collections import Counter
from itertools import product
from math import isqrt, prod
from time import process_time

from flint import ctx, fmpz

from proth_cm58 import advance, lifted_root, principal_depth, valuation
from proth_diffusion_fareywhole import divisors, lift


LEVELS = 6
MODULUS = 5**LEVELS


def position(a):
    """Slot zero merges genus and odd phase. Slot LEVELS is the passing class."""
    return min(valuation(abs(a))//2, LEVELS) if a else LEVELS


def weight(a):
    return 5**position(a) % MODULUS


def coordinate(x):
    signed = x if x % 58 == 1 else -x
    assert signed % 58 == 1
    return (signed-1)//58


def direct(S):
    """Read the theta coefficient by visiting the positive square index."""
    target = (S//2)**2
    n = 1+58*S*S
    answer = 0
    points = 0
    for j in range(1, S//2+1):
        square = n-232*j*j
        x = isqrt(square)
        if x*x != square:
            continue
        a = coordinate(x)
        assert a*(29*a+1)//2+j*j == target
        answer += weight(a)
        points += 1
    return answer % MODULUS, points


def radical_depth(n, powers):
    d = lifted_root(29, n, powers)
    if d is None:
        return -1
    a = 396*pow((5+d)*pow(2, -1, n), 3, n) % n
    b = 2
    for k in range(LEVELS):
        r = lifted_root(b, n, powers)
        if r is None:
            return k
        a, b = advance(a, r, n)
    return LEVELS


def profile(S, direct_checks=False):
    n = 1+58*S*S
    powers = [(int(p), int(e)) for p, e in fmpz(n).factor()]
    assert prod(p**e for p, e in powers) == n
    depth = min(LEVELS, min(principal_depth(p, S) for p, _ in powers))
    # Count nonprincipal, principal at depths 0..5, then all passes.
    counts = [0]*(LEVELS+2)
    for d in divisors(powers):
        if d*d >= n:
            continue
        x, y = (1, S) if d == 1 else lift(S, d)
        a = coordinate(x)
        assert (d % 8 in (5, 7)) == bool(a % 2)
        if a % 2:
            slot = 0
        else:
            slot = 1+position(a)
            # At the final available level, y = S already has valuation u.
            limit = min(valuation(S)-1, LEVELS)
            assert min(slot-1, limit) == min(valuation(y)-1, limit)
        counts[slot] += 1
    assert sum(counts)*2 == prod(e+1 for p, e in powers)
    assert next(j for j, c in enumerate(counts) if c) == depth+1
    merged = [counts[0]+counts[1], *counts[2:]]
    value = sum(c*5**j for j, c in enumerate(merged)) % MODULUS
    error = sum(e//2 for _, e in powers)
    if error <= 1:
        for k in range(1, LEVELS+1):
            assert (value % 5**k == 0) == (depth >= k)
    if direct_checks:
        assert direct(S) == (value, sum(counts))
        assert radical_depth(n, powers) == depth
        assert (len(powers) == 1 and powers[0][1] == 1) == bool(fmpz(n).is_prime())
    return tuple(counts), value, depth, error


def verify():
    period = 4**LEVELS
    for a in range(-period, period):
        expected = 1+4*sum(5**(j-1) for j in range(1, LEVELS+1) if a % 4**j == 0)
        assert weight(a) == weight(a+period) == expected % MODULUS
    cases = [1+6*i for i in range(64)]+[3073+6*i for i in range(4)]
    t = process_time()
    data = [profile(s << 7, True) for s in cases]
    print("Direct labels, points, depth counts, seconds", len(cases),
          sum(sum(c) for c, _, _, _ in data),
          sorted(Counter(d for _, _, d, _ in data).items()), process_time()-t)
    s = 3073+6*1_702_225
    counts, val, depth, error = profile(s << 34)
    assert error == 2 and depth < 1 and val % 5 == 0
    print("Fourth-power exception, counts, depth, residue", counts, depth, val)


def collision():
    """All unweighted dyadic y-counts agree despite opposite level-three flags."""
    for i, expected in ((1203, -1), (1369, 3)):
        S = (3073+6*i) << 12
        n = 1+58*S*S
        factors = [(int(p), int(e)) for p, e in fmpz(n).factor()]
        assert len(factors) == 2
        assert all(p > 2**24 and e == 1 and fmpz(p).is_prime() for p, e in factors)
        x, y = lift(S, factors[0][0])
        counts, residue, depth, _ = profile(S)
        assert sum(counts) == 2 and valuation(y) == 4 and valuation(S) == 12
        assert depth == expected == radical_depth(n, factors)
        print("Collision", i, n, factors, (x, y), coordinate(x), depth, residue % 125)


def formal():
    """Attain all ratios of the two off-identity counts in a cyclic four-group."""
    ratios = {(2, 1)}
    for m in range(2, 26):
        for sign in (-1, 1):
            hist = [1, 0, 0, 0]
            extra = 2 if sign == -1 else 0
            for g in [1]*(m+extra)+[-1]*(m-extra):
                hist = [h+hist[(i-g) % 4] for i, h in enumerate(hist)]
            a = (hist[1]+hist[3])//2
            b = hist[2]//2
            assert a == 4**(m-1)
            assert 2**m * b == a*(2**(m-1)-sign)
            ratios.add((a, b))
    for p in (3, 5, 7, 11, 13, 19, 23):
        assert {b*pow(a, -1, p) % p for a, b in ratios} == set(range(p))


def masks(profiles):
    passed = [v for v in profiles if not any(v[:4])]
    failed = [v for v in profiles if any(v[:4])]
    print("Distinct profiles at level 3, passing and failing", len(passed), len(failed))
    for p in (2, 3, 5, 7):
        checked = 0
        for j in range(5):
            for rest in product(range(p), repeat=4-j):
                weights = (0,)*j+(1,)+rest
                allowed = {v[4]*weights[4] % p for v in passed}
                assert any(sum(a*b for a, b in zip(weights, v)) % p in allowed
                           for v in failed)
                checked += 1
        assert checked == (p**5-1)//(p-1)
        print("Prime modulus, projective masks", p, checked)


def scan():
    start = process_time()
    profiles = set()
    errors = Counter()
    depth_counts = Counter()
    discrepancies = Counter()
    primes = 0
    for i in range(11_071):
        counts, value, depth, error = profile((3073+6*i) << 9)
        primes += sum(counts) == 1
        depth_counts[depth] += 1
        for k in range(1, LEVELS+1):
            if (value % 5**k == 0) != (depth >= k):
                discrepancies[k] += 1
        errors[error] += 1
        if not error:
            profiles.add((*counts[:4], sum(counts[4:])))
    print("Reduced primes, depths, repeated pairs, seconds", primes,
          sorted(depth_counts.items()), sorted(errors.items()), process_time()-start)
    print('Discrepancies by level', sorted(discrepancies.items()))
    masks(profiles)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    verify()
    collision()
    formal()
    scan()
    print("Total CPU", round(process_time()-start, 6))
