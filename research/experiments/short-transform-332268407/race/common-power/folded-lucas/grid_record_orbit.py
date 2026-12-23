"""Check squaring-orbit certificates, half-coefficient reconstruction and bounds."""
from math import gcd
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx
import numpy as np

from grid_seven_record import RECORD


def double_indices(ring, poly):
    """Substitute X² without general polynomial composition."""
    coefficients = [0]*(2*poly.degree()+1)
    coefficients[::2] = [int(c) for c in poly.coeffs()]
    return ring(coefficients)


def reconstruct(ring, odd):
    """Recover monic F from coefficients 1,3,...,p-2 of f=-F."""
    x = ring.gen()
    v = ring([*odd, -1])
    known = x*(double_indices(ring, v)+v*v)
    u = ring.one()
    width = 1
    while width < len(odd)+1:
        width = min(2*width, len(odd)+1)
        error = (double_indices(ring, u)+known-u*u).truncate(width)
        u += (error*(2*u).inverse_series_trunc(width)).truncate(width)
    return -(double_indices(ring, u)+x*double_indices(ring, v))


def invariant(ring, factor):
    negative = ring([(-1)**i*int(c) for i, c in enumerate(factor.coeffs())])
    return double_indices(ring, factor) == -factor*negative


def returns(ring, factor):
    """Only use after proving that squaring induces a substitution modulo F."""
    x = ring.gen()
    value = x*x
    for bit in bin(factor.degree())[3:]:
        value = value.compose_mod(value, factor)
        if bit == "1":
            value = (value*value) % factor
    return value == x


def verify(n, p, odd):
    """Assumes odd n, known prime 2^p-1, and the signed divisor exclusion."""
    if 2*len(odd)+1 != p:
        return False
    ring = fmpz_mod_poly_ctx(n)
    factor = reconstruct(ring, odd)
    if gcd(int(factor(1)), n) != 1 or not invariant(ring, factor):
        return False
    return returns(ring, factor)


def orbit(ring, root, length):
    x = ring.gen()
    factor = ring.one()
    for _ in range(length):
        factor *= x-root
        root = root*root % int(ring.modulus())
    return factor


def odd_coefficients(factor):
    return [int(-factor[i]) for i in range(1, factor.degree(), 2)]


def examples():
    for p, b, c in ((13, 22, 0), (13, 7, 3), (89, 12, 0),
                    (127, 180, 0), (521, 426, 0)):
        prime = (1 << p)-1
        n = b*prime**2+c*prime+1
        assert b*16 < prime and n % 2 and fmpz(prime).is_prime()
        root = pow(3, (n-1)//prime, n)
        assert root != 1 and pow(root, prime, n) == 1
        ring = fmpz_mod_poly_ctx(n)
        factor = orbit(ring, root, p)
        odd = odd_coefficients(factor)
        assert factor == reconstruct(ring, odd)
        assert verify(n, p, odd)
        if p <= 127:
            assert ring.gen().pow_mod(1 << p, factor) == ring.gen()
        coefficients = [min(int(v), n-int(v)) for v in factor.coeffs()]
        height = max(coefficients)
        support = sum(v != 0 for v in coefficients)
        assert sum(v*v for v in coefficients)+height >= n
        assert 2**(support-2) >= p
        odd[0] = (odd[0]+1) % n
        assert not verify(n, p, odd)
        print("p, B or A, c, input bits, support, height bits",
              p, b, c, n.bit_length(), support, height.bit_length())


def false_orbit():
    """The invariant alone accepts this composite with cycles of sizes 3 and 10."""
    p = 13
    n = 378*((1 << p)-1)**2+1
    assert n == 71*357196589
    root = 8502776495
    assert pow(root, 7, n) == 1 and gcd(root-1, n) == 1
    ring = fmpz_mod_poly_ctx(n)
    factor = ring([1]*11)*orbit(ring, root, 3)
    assert factor == reconstruct(ring, odd_coefficients(factor))
    assert gcd(int(factor(1)), n) == 1 and invariant(ring, factor)
    assert not verify(n, p, odd_coefficients(factor))
    assert ring.gen().pow_mod(1 << p, factor) != ring.gen()
    print("Rejected composite", n)


def scan_support():
    """Expand one orbit per cyclic binary necklace over fifteen small fields."""
    total = 0
    for p in (3, 5, 7, 13, 17):
        prime = (1 << p)-1
        labels = np.arange(1, prime, dtype=np.int64)
        active = np.ones(len(labels), dtype=bool)
        rotated = labels
        for _ in range(1, p):
            rotated = 2*rotated % prime
            active &= labels < rotated
        starts = labels[active]
        assert len(starts)*p == prime-1
        fields = []
        multiplier = 2
        while len(fields) < 3:
            q = multiplier*prime+1
            if fmpz(q).is_prime():
                fields.append(q)
            multiplier += 2
        for q in fields:
            assert q < 1 << 30
            for base in range(2, q):
                root = pow(base, (q-1)//prime, q)
                if root != 1:
                    break
            values = np.array([pow(root, int(i), q) for i in starts], dtype=np.int64)
            coefficients = np.zeros((p+1, len(starts)), dtype=np.int64)
            coefficients[0] = 1
            for length in range(1, p+1):
                coefficients[1:length+1] = (
                    coefficients[1:length+1]-values*coefficients[:length]) % q
                values = values*values % q
            assert np.all(coefficients != 0)
            total += len(starts)
        print("Dense orbits at p and fields", p, fields)
    print("Total dense orbits", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    examples()
    false_orbit()
    scan_support()
    print("Record compositions, optional squarings, packed bytes",
          RECORD.bit_length()-1, RECORD.bit_count()-1,
          ((RECORD-1)//2*(3*RECORD+6)+7)//8)
    print("CPU seconds", round(process_time()-start, 3))
