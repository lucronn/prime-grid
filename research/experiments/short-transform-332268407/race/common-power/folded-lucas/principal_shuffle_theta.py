"""Independent parity checks using 1+40*4^j and forced zero subsequences."""
from math import gcd, isqrt, lcm, prod
from time import process_time

from flint import fmpz

from principal_shuffle import counts, determinant_bits
from principal_window import FIRST, endpoints


# For each period d, a fixed prime q divides 1+40*4^j at the given residue j mod d.
FORBIDDEN = {
    3: (7, 1), 5: (11, 4), 6: (13, 3), 10: (41, 0),
    11: (23, 1), 23: (47, 17), 25: (251, 7), 26: (53, 14),
    29: (59, 10), 51: (103, 35), 83: (167, 68),
    86: (173, 22), 89: (179, 63),
}


def representations(j):
    """Count both all and primitive terms at q^(4^j)."""
    target = 4**j
    bound = isqrt(2*target//5)+1
    all_pairs = primitive = 0
    for k in range(-bound, bound+1):
        square = target-k*(5*k+1)//2
        if square <= 0:
            continue
        y = isqrt(square)
        if y*y == square:
            all_pairs += 1
            primitive += gcd(10*k+1, y) == 1
    return all_pairs, primitive


def theta_check():
    start = process_time()
    bits = []
    full = []
    for j in range(19):
        n = 1+40*4**j
        total, primitive = representations(j)
        factors = fmpz(n).factor()
        assert 2*total == prod(e+1 for _, e in factors)
        assert primitive == 1 << (len(factors)-1)
        assert (primitive % 2) == (total == 1) == bool(fmpz(n).is_prime())
        bits.append(primitive % 2)
        full.append(total)
    assert full[0] == 1
    print("counts through j=18", full, "CPU seconds", round(process_time()-start, 4))
    p = 919_101_964_769_489
    assert 1+40*4**25 == 7**2*p and fmpz(p).is_prime()
    print("unrestricted odd impostor at j=25", 7**2*p)
    return bits


def prefix_series(order):
    """Build H(q)=F(q)+H(q^4) through degree 4^order by a coefficient sieve."""
    limit = 4**order
    coefficients = bytearray(limit+1)
    bound = isqrt(2*limit//5)+1
    for k in range(-bound, bound+1):
        offset = k*(5*k+1)//2
        for y in range(1, isqrt(max(0, limit-offset))+1):
            if gcd(10*k+1, y) == 1:
                coefficients[offset+y*y] ^= 1
    for i in range(1, limit//4+1):
        coefficients[4*i] ^= coefficients[i]
    return [coefficients[4**j] for j in range(order+1)]


def batch_check(bits):
    prefixes = prefix_series(8)
    assert prefixes == [sum(bits[:j+1]) % 2 for j in range(9)]
    # Compare the endpoint quotient and determinant on every nonempty subset.
    indices = list(range(2, 9))
    mask_bits = [bool(determinant_bits(counts(1+40*4**j))[0] & 32) for j in indices]
    assert mask_bits == [bits[j] for j in indices]
    for selection in range(1, 1 << len(indices)):
        chosen = [j for i, j in enumerate(indices) if (selection >> i) & 1]
        g, _ = endpoints(7, [2*j+3 for j in chosen])
        answer = 0
        for j in chosen:
            answer ^= prefixes[j] ^ prefixes[j-1]
        assert g % 3 == 1 + answer == 1 + sum(bits[j] for j in chosen) % 2
    print("batch comparisons", (1 << len(indices))-1)


def slice_progressions(stride, offset):
    result = {}
    for d, (_, residue) in FORBIDDEN.items():
        divisor = gcd(stride, d)
        if (residue-offset) % divisor:
            continue
        period = d//divisor
        i = ((residue-offset)//divisor * pow(stride//divisor, -1, period)) % period
        result.setdefault(period, set()).add(i)
    return result


def degree(primes):
    orders = []
    for p in primes:
        assert fmpz(p).is_prime()
        orders.append(next(k for k in range(1, p) if pow(2, k, p) == 1))
    return lcm(*orders)


def spectrum():
    for d, (q, residue) in FORBIDDEN.items():
        assert fmpz(q).is_prime() and pow(4, d, q) == 1
        assert (1+40*pow(4, residue, q)) % q == 0
    even = slice_progressions(2, 0)
    common = (11, 23, 29, 83)
    assert set(common + (3, 5, 13, 43, 89)) <= set(even)
    assert len(even[5]) == 2
    even_bound = degree(common + (13,))*2*3*2*2

    odd_allowed = [j for j in (1, 3, 5) if j % 3 != FORBIDDEN[3][1] and j != FORBIDDEN[6][1]]
    assert odd_allowed == [5]
    odd = slice_progressions(6, 5)
    assert set(common + (5, 17, 25, 89)) <= set(odd)
    assert {r % 5 for r in odd[25]}.isdisjoint(odd[5])
    odd_bound = 6*degree(common + (17,))*3*2

    limit = FIRST//max(FORBIDDEN)
    assert (FIRST-3)//2 > limit
    assert min(even_bound, odd_bound) > limit
    print("progressions, dimension cutoff, branch bounds", len(FORBIDDEN), limit,
          even_bound, odd_bound)
    for length in [FIRST, (FIRST+1)//2]:
        print("length, largest excluded dimension", length, length//89)


if __name__ == "__main__":
    batch_check(theta_check())
    spectrum()
