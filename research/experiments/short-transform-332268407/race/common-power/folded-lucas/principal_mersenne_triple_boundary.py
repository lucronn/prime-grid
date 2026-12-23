"""Verify the 2-adic structure and reflection of the three-position test."""

from math import gcd

from principal_mersenne_runs import factors, prime_table, quarter_bit


def early_positions():
    early = identities = powers = 0
    for w in range(4, 18):
        t = 1 << w
        for a in range(1, 128, 2):
            q = t*a-1
            chi = int(a % 8 in (3, 5))
            for j in range(2, 2*w+1):
                assert quarter_bit(q, j) == (1 ^ (chi if j == 2*w else 0))
                early += 1
            for j in range(w+2, 2*w+7):
                r = 2 << (j-w)
                c = pow(a, -1, 2*r)
                expected = 1 ^ quarter_bit(c, j-w) ^ quarter_bit((c-t) % (2*r), j-w)
                assert quarter_bit(q, j) == expected
                identities += 1
            f3 = boundary = 0
            for e in range(1, 18):
                f3 ^= quarter_bit(q**e, 3)
                boundary ^= quarter_bit(q**e, 2*w)
                assert (f3 ^ (e % 2)) == int(e % 4 in (2, 3))
                if e % 4 in (0, 1):
                    expected = (1 ^ chi) if e % 4 else int(e % 8 == 4)
                    assert boundary == expected
                    powers += 1
    print("early offsets, reductions, repeated power checks", early, identities, powers)


def literal_duals():
    """No floor sums. XOR the actual two lists of multiples."""
    checks = 0
    for p in range(5, 22, 2):
        n = (1 << p)-1
        for d in range(1, 1 << ((p+1)//2), 2):
            if n % d:
                continue
            b = n//d
            assert d % 8 in (1, 7) and b % 8 in (1, 7)
            first = second = 0
            for x in range(b, n//4+1, b):
                first ^= x
            for x in range(d, n//4+1, d):
                second ^= x
            assert first == second
            for j in range(2, p):
                assert quarter_bit(d, j) == ((d//4) ^ (first >> (p-1-j))) & 1
            checks += 1
    print("literal divisor pairs", checks)


def inversion():
    checks = 0
    for j in range(2, 15):
        modulus = 16 if j == 2 else 2 << j
        for d in range(1, modulus, 2):
            inv = pow(d, -1, modulus)
            assert (quarter_bit(d, j) ^ quarter_bit(inv, j)) == int(d % 8 in (3, 5))
            checks += 1
    print("inverse checks", checks)


def complementary_reduction():
    checked = 0
    for p in prime_table(127):
        if p < 5:
            continue
        n = (1 << p)-1
        for q, _ in factors(n):
            if q % 16 != 15 or q == n:
                continue
            w = ((q+1) & -(q+1)).bit_length()-1
            a = (q+1) >> w
            b = (n//q-1) >> w
            assert a % 2 == b % 2 == 1 and gcd(a, b) == 1
            assert 2*w < p
            for j in range(w+2, p):
                assert quarter_bit(q, j) == 1 ^ quarter_bit(a, j-w) ^ quarter_bit(b, j-w)
                checked += 1
    print("paired reductions", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    early_positions()
    literal_duals()
    inversion()
    complementary_reduction()
