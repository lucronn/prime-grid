"""Adaptive order checks for n = 1 + B^D. Runs reduced powers only."""
from functools import lru_cache
from math import prod
from operator import index

import gmpy2 as g
from flint import arb, ctx, fmpz

W = 273_992_304_024_574_539_740_328_983_693_440
FIRST = 41_974_809
STOP = 50_363_417
D = 1 << 21


@lru_cache(maxsize=256)
def primary_parts(base):
    """Return the complete prime-power factors, checking the decomposition."""
    factors = fmpz(base).factor()
    if not all(q.is_prime() for q, _ in factors):
        raise ArithmeticError("unproven primary factor")
    parts = tuple(sorted(int(q)**e for q, e in factors))
    if prod(parts) != base:
        raise ArithmeticError("incomplete primary decomposition")
    return parts


def complements(n, z, pieces):
    """Emit z raised to the product of all pieces except one, in order."""
    if len(pieces) == 1:
        yield z
        return
    cut = len(pieces)//2
    left, right = pieces[:cut], pieces[cut:]
    yield from complements(n, g.powmod(z, prod(right), n), left)
    yield from complements(n, g.powmod(z, prod(left), n), right)


def marked_product(base, n, z, j, early):
    # For discovery, reject a failed terminal equality before building the tree.
    if early and g.powmod(z, base**j, n) != 1:
        return 0
    parts = primary_parts(base)
    pieces = tuple(a**j for a in parts)
    m = 1
    differences = g.mpz(1)
    for i, value in enumerate(complements(n, z, pieces)):
        # The cheapest leaf also verifies z^(B^j) = 1.
        if i == 0 and not early and g.powmod(value, pieces[0], n) != 1:
            return 0
        if value != 1:
            m *= parts[i]
            differences = differences*(value-1) % n
    return m if g.gcd(differences, n) == 1 else 0


def verify(base, degree, seed):
    """Run the full proof from the seed. A False result can need another seed."""
    b, degree = index(base), index(degree)
    if b < 2 or b % 2 or degree < 4:
        return False
    exponent = g.mpz(b)**(degree-2)
    n = exponent*(b*b) + 1
    z = g.powmod(seed, exponent, n)
    m = marked_product(b, n, z, 2, early=True)
    if m*m < 2*b:
        return False
    # The threshold alone suffices if 2^(D-2) >= B².
    if degree-2 >= (b*b-1).bit_length():
        return True
    return bool(g.mpz(m)**(2*(degree-2)) >= n-1)


def verify_checkpoint(base, degree, checkpoint, d, j=64):
    """Verify a standalone checkpoint, allowing no trust in its provenance."""
    b, degree, d, j = map(index, (base, degree, d, j))
    length = degree - d - j
    if b < 2 or b % 2 or degree < 4 or d < 0 or j < 1:
        return False
    if 3*length <= degree:
        # The fourth-root descent needs every prime of B marked.
        quarter = degree//4
        if degree % 4 or quarter < 3 or quarter % 3 == 0 or length < quarter:
            return False
        if g.iroot(b, 3)[1]:
            return False
    n = 1 + g.mpz(b)**degree
    z = g.powmod(checkpoint, g.mpz(b)**length, n)
    m = marked_product(b, n, z, j, early=False)
    if m == b:
        return True
    if not m or 3*length <= degree:
        return False
    # The cube-root shortcut uses only a factor whose square divides n-1.
    power = min(length, degree//2)
    if g.mpz(m)**(3*power) > n:
        return True
    return length > power and bool(g.mpz(m)**(2*length) >= n-1)


def measure():
    ctx.prec = 160
    assert len(primary_parts(W)) == 15
    assert W % 3 and W % 128 == 0
    assert all(e % 3 for _, e in fmpz(W).factor())
    assert prod(int(q) for q, _ in fmpz(W).factor()) > STOP
    outside = [q for q in range(2, 38) if W % q and fmpz(q).is_prime()]
    assert outside == [3, 7, 11, 13, 23, 29, 37] and prod(outside) > STOP
    assert 1 << 158 < W*FIRST**2
    assert 21 << 144 < 5**64
    length = D//4
    d = D-length-64
    print("degree, checkpoint exponent index, replay length", D, d, length)
    for t in (FIRST, STOP-1):
        b = W*t*t
        assert b.bit_length() == 159
        scale = arb(b).log()/arb(2).log()
        print("endpoint", t)
        for name, k in (("n", D), ("full", D-2), ("producer", d), ("replay", length)):
            bits = 1+int((k*scale).floor().unique_fmpz())
            windows = (bits-1)//5
            print(name, "bits", bits, "short base", 5*windows, windows,
                  "general", bits-1, (bits+5)//6-1)


def exact_controls():
    for b, degree in ((2, 4), (4, 4), (6, 4), (4, 8)):
        n = 1 + b**degree
        assert fmpz(n).is_prime()
        parts = primary_parts(b)
        expected = 0
        for mask in range(1 << len(parts)):
            m = prod(a for i, a in enumerate(parts) if mask >> i & 1)
            if m*m >= 2*b and m**(2*(degree-2)) >= n-1:
                ways = prod(a*a-1 for i, a in enumerate(parts) if mask >> i & 1)
                expected += ways*(n-1)//(b*b)
        actual = sum(verify(b, degree, g0) for g0 in range(1, n))
        print("all units", n, actual, expected)
        assert actual == expected
    n = 1 + 8**8
    assert n == 257*65281 and marked_product(8, n, n-1, 2, True) == 8
    assert not verify(8, 8, -1) and not verify_checkpoint(8, 8, -1, 3, 2)
    # A valid terminal equality with disjoint local marks needs the gcd guard.
    n = 7*13
    z = next(x for x in range(1, n) if x % 7 == 6 and x % 13 == 3)
    assert pow(z, 36, n) == 1 and pow(z, 9, n) != 1 and pow(z, 4, n) != 1
    assert marked_product(6, n, z, 2, True) == 0


def panel():
    labels = primes = initial = checked = full_length = 0
    for degree in (4, 8, 16, 32, 64, 128):
        length = degree//3+1
        j = min(64, max(2, degree//2))
        d = degree-length-j
        for b in range(2, 257, 2):
            n = 1 + g.mpz(b)**degree
            prime = bool(fmpz(int(n)).is_prime())
            labels += 1
            primes += prime
            for seed in range(3, 300):
                decision = verify(b, degree, seed)
                if seed == 3:
                    initial += decision
                y = g.powmod(seed, g.mpz(b)**d, n)
                independent = verify_checkpoint(b, degree, y, d, j)
                if not prime:
                    assert not decision and not independent
                    break
                if not (decision and independent):
                    continue
                # Direct powers and the product tree agree at every leaf.
                z = g.powmod(y, g.mpz(b)**length, n)
                pieces = [a**j for a in primary_parts(b)]
                actual = list(complements(n, z, pieces))
                assert actual == [g.powmod(seed, (n-1)//a, n) for a in pieces]
                assert not verify_checkpoint(b, degree, 1, d, j)
                assert not verify_checkpoint(b, degree, 0, d, j)
                checked += 1
                full_length += int(j == 64)
                break
            else:
                raise AssertionError("no suitable small seed")
    assert primes == checked and full_length > 0
    print("labels, primes, seed 3 passes, independently checked, j=64 primes",
          labels, primes, initial, checked, full_length)


def fourth_root_controls():
    # Test the valuation identity and its integer polynomial expansion.
    for radical in (2, 6, 10, 30):
        for t in range(1, 7):
            coefficient = radical**4*t*t - 2
            previous, current = 0, 1
            for j in range(1, 121):
                for p in primary_parts(radical):
                    assert g.remove(current, p)[1] == g.remove(j, p)[1]
                if j <= 20:
                    expansion = sum(int(g.comb(j+i, 2*i+1))*(-coefficient-2)**i
                                    for i in range(j))
                    assert current == (-1)**(j-1)*expansion
                previous, current = current, coefficient*current - previous
    # With a cube base the forbidden split can actually occur.
    splits = 0
    for b in range(2, 17, 2):
        n = 1 + b**16
        radical = prod(int(q) for q, _ in fmpz(b).factor())
        f = b**4*radical
        found = False
        for a in range(1, (b**8-1)//f+1):
            found |= n % (1+a*f) == 0
            splits += 1
        assert found == (b == 8)
    counts = [0, 0, 0, 0]
    for degree in (16, 32, 64, 128):
        length = degree//4
        j = 64 if degree == 128 else min(8, length)
        d = degree - j - length
        for b in range(2, 257, 2):
            n = 1 + g.mpz(b)**degree
            prime = bool(fmpz(int(n)).is_prime())
            y = g.powmod(3, g.mpz(b)**d, n)
            accepted = verify_checkpoint(b, degree, y, d, j)
            assert not accepted or prime
            counts[0] += 1
            counts[1] += prime
            counts[2] += accepted
            if not prime:
                continue
            for seed in range(3, 128):
                if accepted:
                    break
                y = g.powmod(seed+1, g.mpz(b)**d, n)
                accepted = verify_checkpoint(b, degree, y, d, j)
            assert accepted
            for part in primary_parts(b):
                corrupted = g.powmod(y, part**j, n)
                assert not verify_checkpoint(b, degree, corrupted, d, j)
                counts[3] += 1
    print("trial splits", splits, "quarter labels, primes, base-three hits, corruptions", counts)


def omissions():
    b, degree = 30, 32
    n = g.mpz(b)**degree + 1
    assert fmpz(int(n)).is_prime()
    generator = next(a for a in range(2, 256)
                     if all(g.powmod(a, (n-1)//q, n) != 1 for q in (2, 3, 5)))
    for dropped in (1, 2, 3, 5, 6, 10, 15, 30):
        seed = g.powmod(generator, dropped**2, n)
        z = g.powmod(seed, g.mpz(b)**(degree-2), n)
        assert marked_product(b, n, z, 2, True) == b//dropped
        assert verify(b, degree, seed) == (dropped in (1, 2, 3))
    print("all eight omission subsets checked")


if __name__ == "__main__":
    measure()
    exact_controls()
    omissions()
    panel()
    fourth_root_controls()
