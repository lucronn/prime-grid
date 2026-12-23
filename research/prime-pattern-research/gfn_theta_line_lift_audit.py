"""Audit uniqueness of the short lift and the separate zero branch."""

from collections import defaultdict
from math import gcd, isqrt


def conditions(C, J, K):
    p = C & -C
    assert J % C == 0 and p > 8*K
    assert p*p // (4 << (K.bit_length()-1)) > 2*J*K*(K+1)+2*K
    for n in range(1, K+1):
        while n % 3 == 0:
            n //= 3
        assert C % n == 0


def short(D, J, C, K):
    # Compute the literal least inverse at every lifted low digit.
    E = pow(D, -1, J)
    for x in range(K+1):
        A = D+J*x
        y = (pow(A, -1, J*C)-E)//J
        assert 0 <= y < C and A*(E+J*y) % (J*C) == 1
        if y <= K:
            yield x, y


def board(C, J, T, K):
    conditions(C, J, K)
    H = J*T
    assert H % 3 == 1 and T % C == 0 and T <= J
    pairs = defaultdict(list)
    for k in range(1, K+1, 3):
        n = 1+H*k
        for a in range(2, isqrt(n)+1):
            if n % a == 0:
                pairs[a % J].append((a, n//a))
    selected = set(range(1, J, max(1, J//5000))) | set(pairs)
    tested = located = branches = 0
    for D in selected:
        if gcd(D, J) > 1:
            continue
        tested += 1
        E = pow(D, -1, J)
        found = list(short(D, J, C, K))
        assert len(found) <= 1
        located += len(found)
        actual = pairs[D]
        assert sum(a == D for a, _ in actual) <= 1
        assert len(actual) <= 2
        for a, b in actual:
            x, y = a//J, b//J
            assert a % J == D and b % J == E and a < b
            if x:
                assert y >= x and (x, y) in found
            else:
                assert a > K and b < H and b == pow(a, -1, H)
            branches += 1
    print("Board, residues, short hits, actual pairs", C, J, T, K, tested, located, branches)


def negative():
    old = list(short(129, 1024, 1024, 12))
    assert (4, 11) in old and (8, 7) in old
    print("Old precision", old)
    for s in range(14, 19):
        C = 2**s
        K = 12
        assert C*C//32 > 2*C*K*(K+1)+2*K
        for D in range(1, min(C, 6001), 2):
            candidates = list(short(D, C, C, K))
            if len(candidates) >= 2:
                print("Missing odd powers", C, D, candidates)
                return
    print("No missing odd-power collision in bounded search")


def two_branches(n):
    D = (4 << n)-1
    C = 1 << (2*n)
    J, T = C*(68*D-8), C*(17*D+32)
    conditions(C, J, 4)
    H = J*T
    assert T <= J and T % C == 0 and H % 3 == 0
    A = J+D
    B = 4*T-D-2
    assert A < B and A*B == 1+4*H
    a, b = D, (H+1)//D
    assert a < b and a*b == 1+H and b//J > 4
    assert list(short(D, J, C, 4)) == [(1, 1)]
    print("Two branches n, D, central gcd, outer gcd", n, D, gcd(A, B), gcd(a, b))


if __name__ == "__main__":
    for bits in (10, 11, 12):
        C = 1 << bits
        board(C, C, C, 4)
    C = 35 << 17
    board(C, C, C, 7)
    negative()
    for n in (19, 21, 23):
        two_branches(n)
