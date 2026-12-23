"""Small checks for the exact denominator of a smooth inverse sum."""

from collections import Counter
from fractions import Fraction
from math import factorial, gcd, isqrt, prod


M_BITS = 332_192_807
A_BITS = 166_096_418
U_BITS = 55_000_000
H_BITS = 46_200_000
SHIFT_BITS = 1_000_000


def constants():
    assert 8*H_BITS >= M_BITS > 7*H_BITS
    max_q = M_BITS - 7*H_BITS
    assert max_q <= U_BITS - H_BITS
    assert max_q - 2*SHIFT_BITS - 4 - 5*SHIFT_BITS >= 1_790_000
    assert 63 - 999_996 < -64*15_600
    assert A_BITS >= 3*U_BITS
    assert M_BITS * 7 < 10*(1 << 28)  # log(2) < 0.7
    assert A_BITS + 1 < 1 << 28
    assert 21**128 * 2**128 < factorial(128)
    assert 127*30 - 7200 == -3390
    assert Fraction(1, 15*2**29) - Fraction(1, 2**3390) > Fraction(1, 2**34)
    assert (M_BITS + A_BITS)//30 + 58 < A_BITS - 1
    assert ((A_BITS-1)//30).bit_length() - 1 == 22
    assert A_BITS - 1 > 1 << 27
    assert 2*64*7**4 < 5*16**4  # Cotangent dominance at s=4.
    print(f"prime count > 2^{A_BITS-62}, denominator bits > s*2^{A_BITS-62+27}")


def reciprocal_chains():
    width = 1 << 47
    step = 3 << 6
    shifts = (1, 3, 5, 7, 9, 11)
    for start in range(1, step, 2):
        if start % 3 == 0:
            continue
        inverse = pow(start, -1, width)
        coefficients = [inverse * pow(-step*inverse, j, width) % width for j in range(8)]
        values = []
        for t in range(64):
            actual = pow(start + t*step, -1, width)
            assert sum(c*t**j for j, c in enumerate(coefficients)) % width == actual
            values.append(actual)
        for shift in shifts:
            values = [(b-a) % width for a, b in zip(values, values[shift:])]
        slope = factorial(7) * coefficients[7] * prod(shifts) % width
        assert slope != 0
        assert all((b-a) % width == slope for a, b in zip(values, values[1:]))


def convolution(first, second):
    result = [0]*len(first)
    for i in range(1, len(first)):
        if first[i]:
            for j in range(1, (len(first)-1)//i + 1):
                result[i*j] += first[i]*second[j]
    return result


def vaughan_identity(limit=4096, cutoff=16):
    """Use independent integer prime weights in place of logarithms."""
    mobius = [0] + [1]*limit
    mangoldt = [0]*(limit+1)
    additive = [0]*(limit+1)
    for q in range(2, limit+1):
        if additive[q]:
            continue
        for value in range(q, limit+1, q):
            mobius[value] *= -1
        for value in range(q*q, limit+1, q*q):
            mobius[value] = 0
        power = q
        while power <= limit:
            mangoldt[power] = q
            for value in range(power, limit+1, power):
                additive[value] += q
            power *= q

    def split(values):
        return (values[:cutoff+1] + [0]*(limit-cutoff),
                [0]*(cutoff+1) + values[cutoff+1:])

    small_mu, large_mu = split(mobius)
    small_lambda, large_lambda = split(mangoldt)
    ones = [0] + [1]*limit
    first = convolution(small_mu, additive)
    second = convolution(small_mu, convolution(ones, small_lambda))
    third = convolution(large_mu, convolution(ones, large_lambda))
    assert all(mangoldt[i] == first[i] - second[i] + small_lambda[i] + third[i]
               for i in range(1, limit+1))


def is_prime(value):
    return value >= 2 and all(value % d for d in range(2, isqrt(value)+1))


def graph(bits, stop=4096, threshold=32, prime=7):
    width = 1 << bits
    small = prod(q for q in range(2, threshold+1) if is_prime(q))
    qualifying = []
    for q in range(stop//2 + 1, stop, 2):
        if is_prime(q):
            b = pow(q, -1, width)
            if gcd(small, b) == 1 and q*b % 3 == 2:
                assert b > threshold
                qualifying.append(q)
    assert qualifying
    counts, weighted = Counter(), Counter()
    for a in range(threshold+1, stop, 2):
        b = pow(a, -1, width)
        n = a*b
        if b <= threshold or gcd(n, small) != 1 or n % 3 != 2:
            continue
        band = ((a.bit_length()-1)//5).bit_length() - 1
        counts[n] += 1
        weighted[n] += ((band+1)*pow(a, 3, prime) % prime) * pow(b, 3, prime)
    for coefficients in (counts, weighted):
        value = sum(Fraction(c, n*n) for n, c in coefficients.items())
        for q in qualifying:
            products = [n for n in coefficients if n % q == 0]
            assert products == [q*pow(q, -1, width)]
            n = products[0]
            assert 0 < coefficients[n] < q
            factor = 1
            while n % q == 0:
                factor *= q
                n //= q
            assert value.denominator % (factor*factor) == 0
            assert value.denominator % (factor*factor*q) != 0
    print(f"m={bits} graph pairs={counts.total()} qualifying primes={len(qualifying)}")


if __name__ == "__main__":
    constants()
    reciprocal_chains()
    vaughan_identity()
    for exponent in (19, 21, 23):
        graph(exponent)
