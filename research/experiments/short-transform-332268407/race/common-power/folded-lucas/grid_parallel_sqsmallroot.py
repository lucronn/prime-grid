"""No-setup orbit and endpoint checks on 1+36(2^v 3^r)^4."""
from collections import Counter
from math import gcd, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqprimitive import HEIGHT, LAST
from grid_parallel_sqsplits import v_at


def pair(u):
    """The two small signed integers with Eisenstein norm N."""
    return 4*u, 1 + 2*u - 6*u*u


def order_five(n, factors):
    """Only for reduced controls with full factorizations."""
    order = prod((p - 1)*p**(e - 1) for p, e in factors)
    for fp, _ in fmpz(order).factor():
        q = int(fp)
        while order % q == 0 and pow(5, order//q, n) == 1:
            order //= q
    return order


def contains(n, order, target, d):
    """Compare with all order-d elements in the cyclic subgroup of five."""
    return order % d == 0 and any(
        pow(5, (order//d)*j, n) == target for j in range(1, d) if gcd(j, d) == 1
    )


def reciprocity(u, n, w, factors):
    """Compute each local symbol in the orientation from the global root."""
    cubic = quadratic = 0
    for p, e in factors:
        assert p % 12 == 1
        sign = pow(5, (p - 1)//2, p)
        assert sign in (1, p - 1)
        quadratic += e*(sign == p - 1)
        value = pow(5, (p - 1)//3, p)
        character = next(i for i in range(3) if pow(w, i, p) == value)
        cubic += e*character
    epsilon = 1 if u % 5 == 3 else -1
    assert cubic % 3 == epsilon % 3
    assert quadratic % 2 == 1 and fmpz(5).jacobi(n) == -1


def direct(n, x, y):
    """Return the path length or a separating invariant cycle on failure."""
    first, last = x % n, y % n
    current, steps = first, 0
    while True:
        steps += 1
        current = 5*current % n
        if current == last:
            return True, steps
        if current == first:
            return False, steps


def linear_check(n, x, y, prime):
    """Independently check a sparse incidence solution or dual witness over F2."""
    first, last = x % n, y % n
    support = bytearray(n)
    current = first
    while not support[current] and current != last:
        support[current] = 1
        current = 5*current % n
    if prime:
        boundary = bytearray(n)
        for i, present in enumerate(support):
            if present:
                boundary[i] ^= 1
                boundary[5*i % n] ^= 1
        assert boundary.count(1) == 2 and boundary[first] and boundary[last]
    else:
        assert support[first] and not support[last]
        assert all(not present or support[5*i % n] for i, present in enumerate(support))


def reduced():
    totals = Counter()
    repeated = exceptions = 0
    for r in range(1, 22):
        for v in range((r + 1) % 2, 34, 2):
            u = 3**r*2**v
            n = 1 + 36*u**4
            if n.bit_length() > 140:
                continue
            x, y = pair(u)
            z = y*pow(x, -1, n) % n
            assert x*x - x*y + y*y == n and gcd(x, n) == 1
            assert (z*z - z + 1) % n == 0
            assert 0 < x < -y < x - y
            assert ((x - y) + z*y) % n == 0
            assert min(max(abs(a), abs(b)) for a, b in (
                (x, y), (-y, x - y), (x - y, x)
            )) == -y
            w = (-z) % n
            l = endpoint(u)*pow(2, -1, n) % n
            epsilon = 1 if u % 5 == 3 else -1
            assert pow(l, 2, n) == pow(z, -epsilon, n)
            factors = [(int(p), e) for p, e in fmpz(n).factor()]
            assert prod(p**e for p, e in factors) == n
            repeated += any(e > 1 for _, e in factors)
            exceptions += gcd(2*v + 1, 2*r + 1) > 1
            reciprocity(u, n, w, factors)
            prime = bool(fmpz(n).is_prime())
            order = order_five(n, factors)
            opposite = contains(n, order, n - 1, 2)
            third = contains(n, order, w, 3)
            sixth = contains(n, order, z, 6)
            twelfth = contains(n, order, l, 12)
            binary = 2**(4*v + 2) > 3**(4*r + 2)
            assert (opposite if binary else third) == sixth == twelfth == prime
            assert (opposite and third) == prime
            totals[binary, prime] += 1
            if order <= 2_100_000:
                found, steps = direct(n, x, y)
                assert found == prime
                if prime:
                    assert steps == (-epsilon*(n - 1)//6) % order
                else:
                    assert steps == order
                if n <= 4_000_000:
                    linear_check(n, x, y, prime)
                print("Walk U, N, reached, steps", u, n, found, steps)
    print("Reduced labels by binary dominance and primality", totals)
    print("Repeated-factor labels and exponent-gcd rejects", repeated, exceptions)


def ambiguous_roots():
    # A primitive cube root in the subgroup can have the wrong orientation.
    u = 18
    n = 1 + 36*u**4
    x, y = pair(u)
    canonical = -y*pow(x, -1, n) % n
    order = order_five(n, [(73, 1), (51_769, 1)])
    wrong = pow(5, order//3, n)
    assert (wrong**2 + wrong + 1) % n == 0
    assert not contains(n, order, canonical, 3)
    assert gcd(canonical - wrong, n) not in (1, n)
    nonunit = 51_769
    assert direct(n, nonunit, -canonical*nonunit) == (True, 12)
    print("Order, canonical root, other root, gcd",
          order, canonical, wrong, gcd(canonical - wrong, n))

    # On a ternary-dominant label the binary test can pass.
    u = 3**9
    n = 1 + 36*u**4
    exponent = 18_254_752_838_411_814
    assert n == 37*257_265_133*567_655_717
    assert pow(5, exponent, n) == n - 1
    assert 3**38 > 2**2


def target():
    split = LAST//2
    log3 = arb(3).log()/arb(2).log()
    for r in (1, split, split + 1, LAST):
        v = v_at(r)
        assert (4*v + 2 > (4*r + 2)*log3) == (r <= split)
        assert HEIGHT <= v + r*log3 < HEIGHT + 2
    print("Binary last, ternary first", split, split + 1)
    print("Log2 bounds for |Y|", 2*HEIGHT + 2, 2*HEIGHT + 4 + 1 + log3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    target()
    reduced()
    ambiguous_roots()
    print("CPU seconds", round(process_time() - start, 4))
