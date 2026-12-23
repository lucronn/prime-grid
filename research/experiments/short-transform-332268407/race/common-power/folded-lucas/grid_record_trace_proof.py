"""Independent checks for signed trace hits on the original midpoint grid."""
from math import gcd, prod

from flint import ctx, fmpz

from grid_record_minus import trace
from grid_record_neighbor import RECORD, S, bridge, initial_value, seed

P_MIN_BITS = 14_908_000


def size_checks():
    """Compare exponents as integers. No record-size modular powers are needed."""
    r = RECORD-2*S
    assert r == 17_013_583 and r % 2
    c = 58
    low = P_MIN_BITS
    # |v| < 2^low gives |F(v)| < (H-1)|v|.
    assert max(4*low, c+2*max(2*low, r)) + 2 < S
    assert 5*(r//2-1) > c
    product = S+2*r+c+1
    largest = product-3*low
    assert largest+3 < S
    lower_w = (S-1)//2
    pair = product-2*lower_w+2
    small = pair-low
    assert small+3 < lower_w
    # |w|^2 < 4|zw|, g <= 2w^2/H.
    carry = product-2*low+3-S
    left_lower = 3*low+1
    left_upper = 3*small+4
    right_upper = max(r+c+1, carry)+1
    assert c+2 < low and right_upper < left_lower < left_upper < S-1
    print("log2 bounds for product, largest, small pair, smaller two, g",
          product, largest, pair, small, carry)
    print("remainder lhs interval and rhs ceiling", left_lower, left_upper, right_upper)


def signed(n, p, s, a, u):
    initial = initial_value(u, a, s, n)
    passed, middle, end = bridge(initial, p, n)
    if not passed or gcd(middle, n) != 1:
        return passed, None
    witness = (end+initial)*pow(middle, -1, n) % n
    return True, witness


def false_positive():
    p, s, a = 31, 5, 1041
    h, d = 1 << s, 1 << p
    n = h*(a*(d-1))**2-1
    primes = (276_130_177, 579_158_316_214_721_951)
    assert prod(primes) == n and all(fmpz(q).is_prime() for q in primes)
    # Rebuild two local traces from group powers and combine their square roots.
    roots = []
    for q, start, exponent, order in zip(primes, (15, 5), (410_908, 262_299_962_053_769),
                                          (7, 23), strict=True):
        local = trace(start, exponent, q)
        root = int(fmpz(local-2).sqrtmod(q))
        assert (root*root+2) % q == local
        roots.append(root)
        projected = initial_value(local, a, s, q)
        assert projected != 2 and trace(projected, order, q) == 2
        assert (q-1) % h == 0 or (q+1) % h == 0
        branches = ((d-1)**2, (d+1)**2, (d-1)**2-2, (d+1)**2-2)
        print("factor, local order, branches", q, order, [i for i, k in enumerate(branches) if k % order == 0])
    base = sum(x*(n//q)*pow(n//q, -1, q) for x, q in zip(roots, primes)) % n
    if base % 2 == 0:
        base = n-base
    assert gcd(base, n) == 1 and fmpz(base*base+4).jacobi(n) == -1
    u = (base*base+2) % n
    accepted, witness = signed(n, p, s, a, u)
    assert accepted and gcd(witness-2, n) == 1
    assert gcd(trace(witness, d-1, n)-2, n) == 1
    assert not fmpz(n).is_prime()
    print("composite, signed seed d, proposed trace", n, base, witness)


def controls():
    tested = primes = certified = 0
    for p, s in ((31, 5), (61, 19), (89, 37), (127, 55)):
        h, m = 1 << s, (1 << p)-1
        assert fmpz(m).is_prime()
        for a in range(3, 1536, 6):
            b = h*a*a
            assert b < m-1
            n = b*m*m-1
            u = seed(n)
            accepted, witness = signed(n, p, s, a, u)
            prime = bool(fmpz(n).is_prime())
            tested += 1
            primes += prime
            if prime:
                assert accepted and witness == -trace(u, b*m//2, n) % n
            if witness is None or witness == 2:
                continue
            proven = gcd(witness-2, n) == 1 and trace(witness, m, n) == 2
            assert proven == prime
            certified += proven
    print("tested, primes, certified", tested, primes, certified)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    size_checks()
    false_positive()
    controls()
