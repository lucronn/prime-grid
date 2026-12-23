"""Single-residue lift check and full unitary parity on short positive lines."""

from collections import Counter
from math import gcd, isqrt

from pell import floor_sum


def hits(d, J, C, stop):
    # All solutions in a small square, for controls only.
    e = pow(d, -1, J)
    carry = (d*e-1)//J
    for x in range(stop+1):
        y = (-e*(carry+e*x)) % C
        if y <= stop:
            yield (x, y)


def locate(d, inverse, J, C, K):
    """Find the sole possible pair with 1 <= x <= sqrt(K), 1 <= y <= K."""
    e, digit = inverse % J, (inverse//J) % C
    slope = -e*e % C
    intercept = (digit+slope-1) % C

    def prefix(n):
        return (floor_sum(n, C, slope, intercept)
                - floor_sum(n, C, slope, intercept-K))

    low, high = 0, isqrt(K)
    size = prefix(high)
    assert size <= 1
    if not size:
        return None
    while low+1 < high:
        mid = (low+high)//2
        if prefix(mid):
            high = mid
        else:
            low = mid
    x = high
    y = (digit+slope*x) % C
    assert 1 <= y <= K and (d*e-1)//J % C == (-x*e-y*d) % C
    return x, y


def check_bound(J, C, K):
    two = C & -C
    assert J % C == 0 and two > 8*K
    root_modulus = two*two >> (1+K.bit_length())
    assert root_modulus > 2*J*K*(K+1)+2*K
    for i in range(1, K+1):
        while i % 3 == 0:
            i //= 3
        assert C % i == 0


def read_group(J, T, C, K, d, stats):
    H = J*T
    if gcd(d, J) != 1:
        return []
    coprime = gcd(d, T) == 1
    inv = pow(d, -1, H if coprime else J*C)
    out = []
    if coprime and 1 < d < inv:
        k = (d*inv-1)//H
        if 1 <= k <= K and k % 3 == 1:
            out.append((k, d, inv))
            stats["unbalanced"] += 1
    stats["unit groups"] += 1
    pair = locate(d, inv, J, C, K)
    if not pair:
        return out
    stats["short"] += 1
    x, y = pair
    a, b = d+J*x, inv % J+J*y
    k, rem = divmod(a*b-1, H)
    if rem or a >= b or k > K or k % 3 != 1:
        stats["filtered"] += 1
        return out
    stats["central"] += 1
    out.append((k, a, b))
    return out


def check_board(J, T, C, K, exhaustive, stats):
    check_bound(J, C, K)
    H = J*T
    assert T <= J and T % C == 0 and H % 3 == 1
    assert all(H % i == 0 for i in range(2, K+1) if i % 3)
    direct = []
    for k in range(1, K+1, 3):
        n = 1+H*k
        direct.extend((k, a, n//a) for a in range(3, isqrt(n)+1, 2) if n % a == 0)
    if exhaustive:
        residues = range(1, J)
    else:
        residues = {a % J for k, a, b in direct}
        residues.update(range(1, J, max(1, J//1000)))
    got = []
    for d in residues:
        if gcd(d, J) == 1:
            literal = list(hits(d, J, C, K))
            assert len(literal) <= 1
            inv = pow(d, -1, J*C)
            xy = locate(d, inv, J, C, K)
            assert [p for p in literal if 1 <= p[0] <= isqrt(K) and p[1]] == ([] if xy is None else [xy])
        got.extend(read_group(J, T, C, K, d, stats))
    assert sorted(got) == sorted(direct)
    for end in range(0, (K+2)//3+1):
        pairs = [(a, b) for k, a, b in got if k <= 3*end-2]
        marks = end + sum(gcd(a, b) == 1 for a, b in pairs)
        primes = sum(all(row[0] != k for row in direct) for k in range(1, 3*end, 3))
        assert marks % 2 == primes % 2
        stats["prefixes"] += 1
    stats["boards"] += 1


def collisions():
    assert set(hits(129, 1024, 1024, 12)) == {(4, 11), (8, 7), (12, 3)}
    assert (1024**2 >> 1) > 2*1024*12*13+24 > (1024**2 >> 4)
    # The relation alone need not give a square ratio modulo a dyadic C.
    C, K = 1 << 14, 12
    assert (C*C >> (1+K.bit_length())) > 2*C*K*(K+1)+2*K
    candidates = [d for d in range(1, C, 2) if (11*d*d-3) % C == 0]
    assert len(candidates) == 4 and isqrt(33)**2 != 33
    found = [(d, list(hits(d, C, C, K))) for d in range(1, C, 2)]
    print("Nonsquare ratio residues and collisions", candidates,
          [(d, pairs) for d, pairs in found if len(pairs) > 1][:3])


def powers():
    # Check the exact marker independently with literal trial divisors.
    count = wrong_ordinary = 0
    for n in range(5, 80000, 12):
        pairs = [a for a in range(1, isqrt(n)+1) if n % a == 0]
        unit_bit = sum(gcd(a, n//a) == 1 for a in pairs) % 2
        odd = n-1
        shift = odd & -odd
        if shift > isqrt(n):
            assert unit_bit == int(len(pairs) == 1)
            count += 1
            wrong_ordinary += len(pairs) % 2 != unit_bit
    print("Proth labels, ordinary errors", count, wrong_ordinary)
    assert wrong_ordinary and count
    # Odd prime powers survive the unitary bit in the absence of the width condition.
    n = 5**3
    assert n % 12 == 5 and sum(n % a == 0 and gcd(a, n//a) == 1
                                for a in range(1, isqrt(n)+1)) % 2


def controls():
    stats = Counter()
    for t, v, w in ((10, 1, 1), (11, 1, 1), (12, 1, 1), (12, 5, 5)):
        C = 1 << t
        check_board(C*v, C*w, C, 4, True, stats)
    print("Full", stats)
    large = Counter()
    for v, w in ((7, 1), (11, 5)):
        check_board(v << 13, w << 13, 1 << 13, 4, False, large)
    C = 35 << 16
    check_board(C, C, C, 7, False, large)
    print("Transfer", large)
    collisions()
    powers()


if __name__ == "__main__":
    controls()
