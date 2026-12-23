"""First norm layer, root counts, divisor moments and a collision."""

from math import comb, factorial, gcd, isqrt
from time import process_time

from flint import ctx, fmpq, fmpq_poly, fmpz


TARGET_U = 166_096_403
CASES = ((58_017_818, 154_579), (58_631_616, 145_829))


def v2(n):
    return (n & -n).bit_length()-1


def check_pair():
    numbers = []
    signatures = []
    for i, p in CASES:
        s = 3073+6*i
        n = 1+58*(s << 179)**2
        q, remainder = divmod(n, p)
        assert not remainder and q > p > 2**17 and n.bit_length() == 421
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        assert (p % 125, q % 125) == (79, 87)
        assert p % 8 == q % 8
        numbers.append(n)
        signatures.append([((1+pow(p, j, 500))*(1+pow(q, j, 500))) % 500
                           for j in range(100)])
        print("Label, s, p, q mod 8, first count", i, s, p, q % 8, int(p % 4 == 3))
    assert v2(numbers[0]-numbers[1]) == 362
    assert signatures[0] == signatures[1]
    assert CASES[0][1] % 4 == 3 and CASES[1][1] % 4 == 1
    print("Shared low bits, checked moment period", 362, len(signatures[0]))


def weights(K):
    """No constant coefficient, pointwise indicator modulo 2**K."""
    x = fmpq_poly([0, 1])
    product = fmpq_poly([1])
    W = fmpq_poly()
    for j in range(1, K+1):
        product *= x-(2*j-1)
        W += product*fmpq((-1)**(j+1), 2*factorial(j))
    degree = K+(K % 2 == 0)
    if degree > K:
        product *= x-(2*K+1)
    P = W-product*(W[0]/product[0])
    assert P[0] == 0 and P.degree() == degree
    shift = 1+v2(factorial(K))
    modulus = 1 << (K+shift)
    coefficients = []
    for c in (P*(1 << shift)).coeffs():
        assert c.q % 2 == 1
        coefficients.append(int(c.p)*pow(int(c.q), -1, modulus) % modulus)
    for d in range(1, 514, 2):
        scaled = sum(a*pow(d, j, modulus) for j, a in enumerate(coefficients))
        assert scaled % modulus == (int(d % 4 == 3) << shift)
    # Top finite difference for the lower bound.
    top = sum((-1)**(K-j)*comb(K, j)*(j % 2) for j in range(K+1))
    assert v2(top) == K-1
    assert (v2(int(W[0].q)) == shift) == (K % 2 == 0)
    return coefficients, shift, modulus


def check_small():
    rules = [weights(K) for K in range(2, 13)]
    checked = raw_odd = unitary_odd = powers = primes = 0
    for n in [*range(9, 4097, 8), 17**3, 41**3]:
        if isqrt(n)**2 == n:
            continue
        small = [d for d in range(1, isqrt(n)+1) if n % d == 0]
        divisors = small+[n//d for d in small]
        raw = sum(d % 4 == 3 for d in small)
        unitary = sum(d % 4 == 3 and gcd(d, n//d) == 1 for d in small)
        sigma = [sum(d**j for d in divisors) for j in range(14)]
        assert (sigma[2]-sigma[1]-4*raw) % gcd(16, n-1) == 0
        for coefficients, shift, modulus in rules:
            result = sum(a*b for a, b in zip(coefficients, sigma))
            assert result % modulus == (2*raw << shift) % modulus

        phi = fourth = eighth = 0
        for x in range(1, n):
            phi += gcd(x, n) == 1
            y = pow(x, 4, n)
            fourth += y == 1
            eighth += y*y % n == 1
        one_prime = len(fmpz(n).factor()) == 1
        assert phi % 8 == eighth % 8 == 4*(unitary % 2)
        assert (eighth-fourth) % 8 == 4*one_prime
        assert fourth % 8 == 4*((unitary+one_prime) % 2)
        checked += 1
        raw_odd += raw % 2
        unitary_odd += unitary % 2
        primes += fmpz(n).is_prime()
        powers += one_prime
    print("Nonsquares, odd raw, odd unitary, primes, proper powers",
          checked, raw_odd, unitary_odd, primes, powers-primes)
    print("Pointwise and summed weight checks", len(rules)*257, len(rules)*checked)


def check_split():
    S = 8
    n = 1+58*S*S
    root = 58*S
    inv = pow(2*root, -1, n)
    assert (root*root+58) % n == 0
    traces = [0, 0]
    for x in range(1, n):
        if gcd(x, n) != 1:
            continue
        a = (x+1)*pow(2, -1, n) % n
        b = (x-1)*inv % n
        assert (a+root*b) % n == x and (a-root*b) % n == 1
        c, d = 1, 0
        for j in range(1, 10):
            c, d = (c*a-58*d*b) % n, (c*b+d*a) % n
            if j == 5:
                traces[0] += (c, d) == (a, b)
            if j == 9:
                traces[1] += (c, d) == (a, b)
    assert traces == [4, 4]
    print("Split quotient, traces at powers 5 and 9", n, *traces)


def check_size():
    last = 3073+6*(2**26-1)
    assert 2**29 < 58*3073**2 <= 58*last**2 < 2**64
    assert 29*last**2 < 2**63 and 2*TARGET_U+1 > 63
    assert 2*TARGET_U+65 < 2**29
    print("Regular representation dimension exceeds 2 to the power", 2*TARGET_U)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_pair()
    check_small()
    check_split()
    check_size()
    print("CPU seconds", round(process_time()-start, 4))
