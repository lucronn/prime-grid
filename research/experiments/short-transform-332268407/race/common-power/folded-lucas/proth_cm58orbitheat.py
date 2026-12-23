"""Natural smooth folds and complete modular orbits of the class number kernel."""

from math import fsum, gcd, pi, sin, sqrt
from time import process_time

from flint import ctx, fmpz

from proth_cm58thermal import heat, signed


def cycles(n):
    """Return the exact third-interval sum and base-three orbits on the units."""
    assert n % 24 == 17 and all(e == 1 for _, e in fmpz(n).factor())
    signs = [int(fmpz(j).jacobi(n)) for j in range(n)]
    h = sum(signs[1::3])
    owner = [-1]*n
    starts = []
    contributions = []
    order = 0
    for a in range(1, n):
        if not signs[a] or owner[a] >= 0:
            continue
        digits = []
        x = a
        while owner[x] < 0:
            owner[x] = len(starts)
            digit, x = divmod(3*x, n)
            assert x % 3 == digit
            digits.append(digit)
        assert x == a and len(digits) % 2 == 0
        if not order:
            order = len(digits)
        assert len(digits) == order
        assert sum(digits) % 2 == 0
        value = signs[a]*(digits[1::2].count(1)-digits[::2].count(1))
        starts.append(a)
        contributions.append(value)
    assert sum(contributions) == h
    negative = owner[1] == owner[n-1]
    for j, a in enumerate(starts):
        if negative:
            assert contributions[j] % 4 == 2 and order % 4 == 0
        else:
            partner = owner[n-a]
            assert j != partner and contributions[j] == contributions[partner]
            assert contributions[j] % 2 == 0
    dyadic_part = (n-1) & (1-n)
    if n < (1+dyadic_part)**2:
        assert negative == bool(fmpz(n).is_prime())
    assert h % 4 == 2*negative*(len(starts) % 2)
    print("n, h, base-three order, cosets, contains -1", n, h, order, len(starts), negative)
    return h, owner, signs


def rough(n, h, signs):
    D = 3*n
    T = sqrt(D)
    sign3 = (0, 1, -1)
    times = (0.5, 1, 2)
    for weights in ((0, 1, 0), signed()):
        groups = {}
        for j in range(1, int(16*T)+1):
            sign = signs[j % n]*sign3[j % 3]
            if not sign:
                continue
            k = j
            for p in (2, 5, 7, 11, 13):
                while k % p == 0:
                    k //= p
            term = sign*fsum(c*heat(a, j/T) for c, a in zip(weights, times))
            groups[k] = groups.get(k, 0)+term
        assert abs(fsum(groups.values())-h) < 1e-7
        tail = fsum(abs(v) for k, v in groups.items() if k > T/9)
        print("Rough groups, absolute tail divided by T", len(groups), round(tail/T, 10))


def periods(n, owner, signs):
    """Compress the sine transform in the coset basis indexed by powers of two."""
    D = 3*n
    r = 1+max(owner)
    names = {owner[pow(2, j, n)]: j for j in range(r)}
    assert len(names) == r
    data = [[] for _ in range(r)]
    first = [D]*r
    for a in range(1, D):
        j = owner[a % n]
        if j == -1 or a % 3 == 0:
            continue
        value = signs[a % n]*(1 if a % 3 == 1 else -1)
        data[names[j]].append(value*sin(2*pi*a/D))
        first[names[j]] = min(first[names[j]], a)
    row = [fsum(block)/sqrt(D) for block in data]
    assert abs(fsum(row)-1) < 1e-12
    assert abs(fsum(row[2*j % r] for j in range(r))-1) < 1e-12
    for j in range(r):
        inner = fsum(a*row[(k+j) % r] for k, a in enumerate(row))
        assert abs(inner-int(j == 0)) < 1e-12
    print("Sine dimension, +1 dimension, maximum first unit", r, (r+1)//2, max(first))


def limits():
    u = 166_096_403
    b = 24
    exponent = 70_000_000
    # W = 16 B 2^r, r <= B. Each interpolation node is within 16 m^2 W.
    assert 4+2*exponent+4+b+(1 << b) <= u-7
    assert 1+exponent*0.7 < 2**26
    assert 225*2**(2*b+26) < 2**82
    # Burgess estimate uses n < 2^332192870, A <= n^(1/8).
    assert 10*(1+332_192_870*0.7/8) < 2**30
    assert 29*(3073+6*((1 << 26)-1))**2 < 2**63


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    limits()
    for u in range(1, 6):
        n = 1+58*4**u
        h, owner, signs = cycles(n)
        if u == 5:
            rough(n, h, signs)
            periods(n, owner, signs)
    print("Internal CPU", round(process_time()-start, 6))
