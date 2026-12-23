"""Strongly ambiguous cycles for D=58(1+58 S²) and the period-eight sieve."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz


def canonical(word):
    return min(word[i:]+word[:i] for i in range(len(word)))


def direct_cycle(D, divisor):
    """Follow sqrt(D)/divisor through its preperiod and first full period."""
    root = isqrt(D)
    P, Q = 0, divisor
    seen = {}
    digits = []
    while (P, Q) not in seen:
        seen[P, Q] = len(digits)
        digit = (root+P)//Q
        digits.append(digit)
        P = digit*Q-P
        Q, rem = divmod(D-P*P, Q)
        assert rem == 0 and Q > 0
    return canonical(tuple(digits[seen[P, Q]:]))


def unitary_cycle(S, p, m):
    """Construct the period from one small unitary factor and one scale."""
    n = 1+58*S*S
    k = 58//m
    if p == 1:
        return 2*k*S, 2*m*S
    if p < m*S:
        x, P, Q, parity = p, k*S, m*S, 0
    else:
        x, P, Q, parity = m*S, n//p, p, 1
    a, z = divmod(P, x)
    d, y = divmod(Q, x)
    assert a > 0 and d > 0 and gcd(x, y) == 1
    left, right = x, y
    half = []
    while right:
        digit, rem = divmod(left, right)
        half.append(digit)
        left, right = right, rem
    if len(half) % 2 != parity:
        half[-1] -= 1
        half.append(1)
    assert min(half) > 0
    # The continued fraction of x/y gives the transpose of the half matrix.
    half.reverse()
    A, B, C, E = 1, 0, 0, 1
    for digit in reversed(half):
        A, B, C, E = digit*A+C, digit*B+E, A, B
    assert (A, B, C) == (x, y, z)
    return (2*a, *half, 2*d, *reversed(half))


def short_cases():
    small = []
    for K in (1, 2, 29, 58):
        L = 58//K
        for c in range(1, K):
            for j in range(1, (K-1)//c+1):
                b, rem = divmod(c*L+j, K-j*c)
                if rem == 0:
                    small.append(b*c+1)
    assert len(small) == 15
    print("Six-digit exceptional divisors", sorted(set(small)))
    offsets = set()
    for m in (1, 2):
        v = 116//(m*m)
        for i in range(1, (v-1)//2+1):
            for j in range(1, (v-1)//(2*i)+1):
                h = v-2*i*j
                d, rem = divmod(2*j, h)
                if rem == 0:
                    assert d % m == 0
                    offsets.add(d//m)
    print("Eight-digit offsets", sorted(offsets))
    return set(small), offsets


def check_eight(S, p, m, word, offsets):
    """Check both the bounded case and the square relation when it occurs."""
    _, b, c, d = word[:4]
    x = m*S
    i = p//x
    j = ((1+58*S*S)//p)//x
    v = 116//(m*m)
    h = v-2*i*j
    B, E = h*b-2*i, h*d-2*j
    assert h > 0 and c*(B*E-2*v) == -h*(B+E)
    if B*E:
        assert x < 10**14
        return 0
    if B == 0:
        d, i = b, j
    r = d//m
    U = 2*d*(i*d+1)*c+2*i*d+1
    assert r in offsets and U*U == 1+232*r*(S-r)
    return 1


def verify(small, offsets):
    stats = Counter()
    lengths = Counter()
    for u in range(3, 11):
        for s in range(1, 256, 2):
            if s % 3 == 0:
                continue
            S = s << u
            n = 1+58*S*S
            D = 58*n
            blocks = [int(p)**e for p, e in fmpz(n).factor()]
            stats["prime" if fmpz(n).is_prime() else "composite"] += 1
            stats["repeated"] += any(not fmpz(b).is_prime() for b in blocks)
            divisors = [1]
            for block in blocks:
                divisors += [d*block for d in divisors]
            words = set()
            for p in divisors:
                if p*p > n:
                    continue
                for m in (1, 2):
                    word = unitary_cycle(S, p, m)
                    period = len(word)
                    key = canonical(word)
                    assert key not in words
                    words.add(key)
                    assert (period == 2) == (p == 1)
                    if period == 4:
                        assert S <= 58
                    if period == 6:
                        r = isqrt(p//58)
                        assert p in small or (p == 1+58*r*r and S % p == r)
                    if period == 8:
                        stats["eight square"] += check_eight(S, p, m, word, offsets)
                    lengths[period] += 1
                    for factor in (m*p, (58//m)*p, m*(n//p), (58//m)*(n//p)):
                        assert direct_cycle(D, factor) == key
                        stats["ideal comparisons"] += 1
            assert len(words) == 1 << len(blocks)
    print("Direct ideal checks", dict(stats))
    print("Cycle lengths", sorted(lengths.items()))


def cover(r):
    """One bit per prize label. Each periodic mask tests one small modulus."""
    nbytes = 1 << 23
    possible = (1 << (8*nbytes))-1
    for p in range(5, 257, 2):
        if p == 29 or r % p == 0 or not fmpz(p).is_prime():
            continue
        shift = pow(2, 166096403, p)
        squares = {i*i % p for i in range(p)}
        bits = 0
        for i in range(p):
            S = (3073+6*i)*shift
            if (1+232*r*(S-r)) % p in squares:
                bits |= 1 << i
        pattern = sum(bits << (j*p) for j in range(8)).to_bytes(p, "little")
        possible &= int.from_bytes(pattern*(nbytes//p+1), "little")
        if possible == 0:
            return p
    raise AssertionError(("unresolved offset", r))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small, offsets = short_cases()
    verify(small, offsets)
    mid = process_time()
    print("Final sieve primes", [(r, cover(r)) for r in sorted(offsets)])
    end = process_time()
    print("CPU controls, sieve and total", mid-start, end-mid, end-start)
