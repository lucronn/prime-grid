"""An integer lattice for low-bit reconstruction on the circle A^2 + v^2 = n."""

from math import gcd, isqrt
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly

from proth_arc import direct, inverse_square_root
from proth_divisor_order import M


def precision(nbits, k):
    """Safe bit count from the LLL bound. The coordinate v is a multiple of 4."""
    dimension = 2*k+1
    radius_bits = (nbits+1)//2
    numerator = dimension*(k+dimension.bit_length()) + 2*radius_bits*k*(k+1)
    return max(3, 2+numerator//(2*k*dimension))


def branch(n, low, degree, modulus):
    """Taylor series for A, with v = low + 2t and A = 1 mod 4."""
    target = n-low*low
    inverse = inverse_square_root(target, modulus.bit_length())
    a = target*inverse % modulus
    assert a % 4 == 1 and (a*a-target) % modulus == 0
    # A = a + 2w, where a*w + w^2 + low*t + t^2 = 0.
    w = [0]
    rhs = [0, low, 1]
    for i in range(1, degree):
        term = sum(w[j]*w[i-j] for j in range(1, i))
        if i < len(rhs):
            term += rhs[i]
        w.append(-term*inverse % modulus)
    return [a]+[2*c % modulus for c in w[1:]]


def relation(n, low, bits, k):
    """Short F(t)+A*G(t) vanishing on the specified residue class."""
    jets = 2*k
    dimension = jets+1
    step = 1 << (bits-1)
    moduli = [step**(jets-j) for j in range(jets)]
    series = branch(n, low, jets, moduli[0])
    radius = 1 << ((n.bit_length()+1)//2)
    weights = [radius**i for i in range(k+1)] + [radius**i for i in range(1, k+1)]
    # First columns hold Taylor coefficients. Last columns hold the scaled
    # coordinates of the unknown polynomial vector.
    rows = []
    for i in range(dimension):
        if i <= k:
            taylor = [int(j == i) for j in range(jets)]
        else:
            offset = i-k-1
            taylor = [0]*offset+series[:jets-offset]
        tail = [0]*dimension
        tail[i] = weights[i]
        rows.append([c % m for c, m in zip(taylor, moduli)]+tail)
    for j, modulus in enumerate(moduli):
        row = [0]*(jets+dimension)
        row[j] = modulus
        rows.append(row)

    triangular = fmpz_mat(rows).hnf()
    basis = fmpz_mat([row[jets:] for row in triangular.tolist()[jets:]])
    vector = [int(c) for c in basis.lll().tolist()[0]]
    assert any(vector) and dimension*sum(c*c for c in vector) < moduli[0]**2
    assert all(c % weight == 0 for c, weight in zip(vector, weights))
    coefficients = [c//weight for c, weight in zip(vector, weights)]
    for j, modulus in enumerate(moduli):
        assert sum(coefficients[i]*rows[i][j] for i in range(dimension)) % modulus == 0
    return fmpz_poly(coefficients[:k+1]), fmpz_poly(coefficients[k+1:])


def recover(n, low, bits, k):
    """All points with A = 1 mod 4, v positive, v = low mod 2^bits."""
    assert n > 1 and n % 8 == 1 and bits >= precision(n.bit_length(), k)
    assert low % 4 == 0 and 0 <= low < 1 << bits
    if low*low >= n:
        return set()
    f, g = relation(n, low, bits, k)
    v = fmpz_poly([low, 2])
    eliminant = f*f+(v*v-n)*g*g
    assert not eliminant.is_zero() and eliminant.degree() <= 2*k
    points = set()
    for root, _ in eliminant.roots():
        even = low+2*int(root)
        if even <= 0 or even % (1 << bits) != low or even*even >= n:
            continue
        odd = isqrt(n-even*even)
        if odd % 4 != 1:
            odd = -odd
        if odd*odd+even*even == n:
            points.add((odd, even))
    return points


def check_small():
    calls = primitive = 0
    for n in range(17, 3000, 24):
        expected = {(a, v) for a, v in direct(n) if a % 4 == 1 and v > 0}
        for k in (1, 2, 3):
            bits = precision(n.bit_length(), k)
            actual = set()
            for low in range(0, 1 << bits, 4):
                found = recover(n, low, bits, k)
                assert found == {(a, v) for a, v in expected if v % (1 << bits) == low}
                actual.update(found)
                calls += 1
            assert actual == expected
            count = sum(gcd(a, v) == 1 for a, v in actual)
            # Outside the Proth family, proper prime powers can pass.
            assert count % 2 == (len(fmpz(n).factor()) == 1)
            primitive += count
    print("Residue classes and primitive point incidences:", calls, primitive)


def check_proth():
    rows = ((16, 1), (32, 1), (64, 22), (128, 42), (256, 38), (512, 331))
    runs = 0
    for m, j in rows:
        n = 1+((25*(6*j+1)) << m)
        root = pow(3, (n-1)//4, n)
        assert root*root % n == n-1 and fmpz(n).is_prime()
        x, y = n, min(root, n-root)
        while y*y > n:
            x, y = y, x % y
        other = isqrt(n-y*y)
        a, v = (y, other) if y % 2 else (other, y)
        if a % 4 != 1:
            a = -a
        for k in (2, 4, 8):
            bits = precision(n.bit_length(), k)
            low = v % (1 << bits)
            assert recover(n, low, bits, k) == {(a, v)}
            assert not recover(n, low ^ 4, bits, k)
            runs += 2
    print("Proth controls, including incorrect bits:", runs)


def main():
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    start = process_time()
    check_small()
    check_proth()
    for k in (1, 2, 4, 8, 16, 32, 128, 1024):
        print("k, dimension, coordinate bits:", k, 2*k+1, precision(M+3225, k))
    print("CPU seconds:", round(process_time()-start, 3))


if __name__ == "__main__":
    main()
