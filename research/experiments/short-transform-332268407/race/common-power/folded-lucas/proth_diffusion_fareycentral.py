"""Coarse slope collisions via an exact one-variable congruence sieve."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt
from time import process_time

from proth_diffusion_fareyshell import U, odds


def surviving_labels():
    primes = [2*i+1 for i, flag in enumerate(odds(2**20)) if flag]
    powers = [(p, 29*pow(2, 2*U+1, p) % p) for p in primes]
    survivors = []
    for i in range(17):
        s = 3073+6*i
        hit = next((p for p, c in powers if (1+c*s*s) % p == 0), None)
        if hit:
            assert hit < 2**17
        else:
            survivors.append(s)
    assert survivors == [3079, 3085, 3115, 3169]
    print("Odd primes, first four surviving multipliers", len(primes), survivors)

    # This superset includes every candidate from the separate thin prime pass.
    checked = 0
    for g in (1, 29):
        w = 58//g
        for c in range(2**10, isqrt((2**30-1)//w)+1, 2**10):
            for b in range(1, isqrt((2**30-1-w*c*c)//g)+1, 2):
                d = g*b*b+w*c*c
                factor = 58*pow(4, U, d) % d
                assert all((1+factor*s*s) % d for s in survivors)
                checked += 1
    print("Thin form rows with no hits", checked)
    return survivors


def progressions(u, lower, upper):
    """Strict interior Q, retaining every admissible 2-adic and mod-29 class."""
    assert upper < 2**min(65, 2*u-3)
    inverse = pow(pow(2, 2*u-1, 29), -1, 29)
    power = 1
    while 5*power < upper:
        stride = 8*power
        step = 29*stride
        for residue in (0, inverse):
            shift = (residue-5*power)*pow(stride, -1, 29) % 29
            base = 5*power+stride*shift
            first = base+step*((lower-base)//step+1)
            if first < upper:
                length = 1+(upper-1-first)//step
                yield first, step, length
        power *= 4


def square_masks(u, lower, upper):
    """The value tested is (29 E)^2 modulo p."""
    for p in range(3, 252, 2):
        if p == 29 or any(p % j == 0 for j in range(3, isqrt(p)+1, 2)):
            continue
        scale = pow(2, 2*u-1, p)
        squares = {x*x % p for x in range(p)}
        allowed = [29*(Q+scale*(upper-Q)*(Q-lower)) % p in squares
                   for Q in range(p)]
        if not all(allowed):
            yield p, allowed


def periodic_mask(first, step, length, p, allowed):
    """Repeat p decision bits across the whole progression."""
    bits = sum(1 << i for i in range(p) if allowed[(first+i*step) % p])
    repeat_eight = ((1 << (8*p))-1)//((1 << p)-1)
    block = (bits*repeat_eight).to_bytes(p, "little")
    copies = (length+8*p-1)//(8*p)
    return int.from_bytes(block*copies, "little")


def sieve(u, s, t):
    lower, upper = 29*(s-t)**2, 29*(s+t)**2
    rows = list(progressions(u, lower, upper))
    masks = [(1 << length)-1 for _, _, length in rows]
    initial = sum(length for _, _, length in rows)
    steps = 0
    for p, allowed in square_masks(u, lower, upper):
        for i, row in enumerate(rows):
            if masks[i]:
                masks[i] &= periodic_mask(*row, p, allowed)
        steps += 1
        if not any(masks):
            break
    hits = []
    for mask, (first, step, length) in zip(masks, rows):
        while mask:
            lowest = mask & -mask
            hits.append(first+step*(lowest.bit_length()-1))
            mask ^= lowest
    return initial, steps, hits


def check_sieve():
    # Independent enumeration with the doubled-power congruence in E itself.
    checks = 0
    for u, s, t in ((13, 1, 7), (15, 7, 13), (19, 13, 13), (25, 13, 25)):
        lower, upper = 29*(s-t)**2, 29*(s+t)**2
        initial, _, actual = sieve(u, s, t)
        expected = []
        for Q in range(lower+1, upper):
            odd = Q//(Q & -Q)
            if (Q & -Q).bit_length() % 2 == 0 or odd % 8 != 5:
                continue
            value = Q+(2 << (2*u-2))*(upper-Q)*(Q-lower)
            if value % 29:
                continue
            expected.append(Q)
        raw = [first+step*j for first, step, length in progressions(u, lower, upper)
               for j in range(length)]
        assert sorted(raw) == expected and len(raw) == initial
        candidates = expected
        for i, flag in enumerate(odds(252)):
            p = 2*i+1
            if flag and p != 29:
                squares = {29*x*x % p for x in range(p)}
                candidates = [q for q in candidates
                              if (q+2**(2*u-1)*(upper-q)*(q-lower)) % p in squares]
        assert sorted(actual) == candidates
        checks += upper-lower-1
    print("Independent small Q comparisons", checks)


def small_collisions():
    counts = Counter()
    for u in (6, 8, 10, 12):
        N = 1 << (u-1)
        classes = defaultdict(list)
        for s in range(1, 50, 6):
            n = 1+232*N*N*s*s
            for j in range(1, N*s):
                square = n-232*j*j
                x = isqrt(square)
                if x*x != square:
                    continue
                X = x if x % 4 == 1 else -x
                d = min(gcd(n, N*s*X+j), gcd(n, N*s*X-j))
                for signed in (j, -j):
                    classes[signed*pow(X, -1, N) % N].append((s, X, signed, d))
        for points in classes.values():
            for (s, X, j, d), (t, Y, k, e) in combinations(points, 2):
                assert (Y-X) % (8*N) == (k-j) % N == 0
                H, B = (Y-X)//(8*N), (k-j)//N
                lower, upper = 29*(s-t)**2, 29*(s+t)**2
                Q, E = 8*H*H+29*B*B, B*X-8*H*j
                assert 29*E*E == Q+2*N*N*(upper-Q)*(Q-lower)
                if Q == lower or Q == upper:
                    assert H % 29 == 0
                    divisor = abs(E)//gcd(B, H//29)
                    assert min(divisor, (1+232*N*N*s*s)//divisor) == d
                    assert min(divisor, (1+232*N*N*t*t)//divisor) == e
                    counts["endpoint"] += 1
                elif lower < Q < upper:
                    counts["interior"] += 1
                else:
                    assert 2*N*N <= upper
                    counts["short scale"] += 1
    assert counts["endpoint"] and counts["interior"]
    print("Signed point pair checks", dict(counts))


def positive_examples():
    # Each tuple gives two signed points with distinct smaller divisors.
    cases = [
        (13, 360_797, (127, -554191, 518918, 6533), (97, -5338319, 187142, 21929)),
        (19, 4_023_845_236, (16657, -40905469007, -3443006050, 460981),
         (13219, -52339141711, -447748706, 15358333957)),
    ]
    for u, Q, left, right in cases:
        N = 1 << (u-1)
        slopes = []
        for s, X, j, d in (left, right):
            n = 1+232*N*N*s*s
            assert X % 4 == 1 and X*X+232*j*j == n
            assert min(gcd(n, X*N*s+j), gcd(n, X*N*s-j)) == d
            slopes.append(j*pow(X, -1, N) % N)
            if u == 19:
                assert (s-3073) % 6 == 0 and s > 3073
                assert all(n % (2*i+1) for i, flag in enumerate(odds(2**17)) if flag)
        s, X, j, d = left
        t, Y, k, e = right
        assert d != e and slopes[0] == slopes[1]
        assert (Y-X)**2+232*(k-j)**2 == 8*N*N*Q
        assert 29*(s-t)**2 < Q < 29*(s+t)**2
        assert Q in sieve(u, s, t)[2]
        print("Positive control u, slope, interior Q", u, slopes[0], Q)


def target():
    maximum = 3073+6*(2**26-1)
    assert 29*(2*maximum)**2 < 2**65
    assert 2*(58*maximum**2)**2+2**65 < 29*2**124
    assert (58*maximum**2)**2 < 2**127
    assert 2*maximum < 2**30
    survivors = surviving_labels()
    total = 0
    for s, t in combinations_with_replacement(survivors, 2):
        initial, steps, hits = sieve(U, s, t)
        assert not hits
        print("s, t, initial, odd tests", s, t, initial, steps)
        total += initial
    print("All removed", total)


if __name__ == "__main__":
    start = process_time()
    check_sieve()
    small_collisions()
    positive_examples()
    target()
    print("CPU seconds", round(process_time()-start, 4))
