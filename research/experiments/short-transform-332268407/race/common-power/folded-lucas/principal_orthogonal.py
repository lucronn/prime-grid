"""Check an exact divisor count screen via orthogonal pairs and two theta products."""

from functools import lru_cache
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import fmpz

from principal_squaregap import theta_polynomial
from proth_eta import COUNT, EXPONENT
from proth_eta_lattice import reduced_forms
from proth_eta_pair_moduli import MODULUS, count_by_support, derivative, smooth_exponents


WEIGHTS = (48, -36, 16, -3)
MODULI = tuple(12*MODULUS//gcd(12*MODULUS, c) for c in WEIGHTS)


def primorial_bound(extra_bits, trial_bits, next_prime):
    omega = (EXPONENT+extra_bits)//trial_bits
    primes = [p for p in range(2, next_prime) if fmpz(p).is_prime()]
    assert fmpz(next_prime).is_prime()
    assert primes == [p for p in range(2, next_prime)
                      if all(p % d for d in range(2, isqrt(p)+1))]
    modulus = prod(primes)
    power = (omega-1+next_prime-2)//(next_prime-1)
    assert next_prime**power < modulus
    print("Omega, primes, final prime, next prime, power, modulus bits",
          omega, len(primes), primes[-1], next_prime, power, modulus.bit_length())
    return modulus


@lru_cache(None)
def circle(value):
    """All signed ordered representations of value by two squares."""
    pairs = []
    for a in range(-isqrt(value), isqrt(value)+1):
        b = isqrt(value-a*a)
        if a*a+b*b == value:
            pairs.append((a, b))
            if b:
                pairs.append((a, -b))
    return pairs


def shell(value):
    """All norm-value quaternions in the integral coordinate lattice."""
    return np.array([(a, b, c, d) for j in range(value//3+1)
                     for c, d in circle(j) for a, b in circle(value-3*j)], dtype=np.int64)


def ordinary_count(value):
    return sum(len(circle((value-a*a)//3)) for a in range(-isqrt(value), isqrt(value)+1)
               if (value-a*a) % 3 == 0)


def fast_count(value):
    """Compute only the small scale factor, by the sum-of-two-squares theorem."""
    total = 0
    for a in range(isqrt(value)+1):
        rest = value-a*a
        if rest % 3:
            continue
        weight = 2 if a else 1
        if rest == 0:
            total += weight
            continue
        reps = 4
        for p, e in fmpz(rest//3).factor():
            if p % 4 == 3 and e % 2:
                reps = 0
                break
            if p % 4 == 1:
                reps *= e+1
        total += weight*reps
    return total


def pure_vector(scale):
    """Find one pure z of norm scale by testing b and factoring small remainders."""
    for b in range(isqrt(scale)+1):
        remainder = scale-b*b
        if remainder % 3:
            continue
        radius = remainder//3
        if radius and any(p % 4 == 3 and e % 2 for p, e in fmpz(radius).factor()):
            continue
        c, d = circle(radius)[0]
        return (0, b, c, d)
    raise ValueError("No vector of that norm")


def multiply(left, right):
    a, b, c, d = np.asarray(left).T
    e, f, g, h = np.asarray(right).T
    return np.stack((a*e-b*f-3*c*g-3*d*h, a*f+b*e+3*c*h-3*d*g,
                     a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f), axis=-1)


def intertwiner_count(value, z):
    """Count canonical x for which x z = y x has integral y."""
    vectors = shell(value)
    a, b, c, d = vectors.T
    selected = ((a % 4 == 1) & (b % 2 == 0)) | ((c % 4 == 1) & (d % 2 == 0))
    vectors = vectors[selected]
    assert len(vectors)*4 == len(selected)
    products = multiply(multiply(vectors, z), vectors*(1, -1, -1, -1))
    divisible = np.all(products % value == 0, axis=1)
    images = products[divisible]//value
    assert np.all(images[:, 0] == 0)
    assert np.array_equal(multiply(images, vectors[divisible]), multiply(vectors[divisible], z))
    return len(images)


def pairs(n, scale):
    """Exhaustive scalar products. Tile to bound memory on the reduced examples."""
    left = shell(n)*(1, 1, 3, 3)
    right = shell(n*scale)
    count = 0
    for start in range(0, len(right), 512):
        dots = left @ right[start:start+512].T
        count += int(np.count_nonzero(dots == 0))
    return count, len(left)*len(right)


def binary_sum(value, scale):
    """Complete the square in each reduced binary form of determinant scale."""
    total = 0
    for a, t, b in reduced_forms(scale):
        assert a*b-t*t == scale
        for y in range(isqrt(a*value//scale)+1):
            square = a*value-scale*y*y
            x = isqrt(square)
            if x*x != square:
                continue
            signs = 2 if y else 1
            if (x-t*y) % a == 0:
                total += signs
            if x and (x+t*y) % a == 0:
                total += signs
    return total


def check_binary_powers():
    values = [(1+(k << m), 2*k) for m in (3, 5, 7)
              for k in range(2, min(1 << m, (600 >> m)+1), 3)]
    prime_count = 0
    begin = process_time()
    sets = [[binary_sum(n**j, scale) for j in range(1, 5)] for n, scale in values]
    mid = process_time()
    rounds = 1000
    for _ in range(rounds):
        proofs = [pow(3, (n-1)//2, n) == n-1 for n, _ in values]
    end = process_time()
    for (n, scale), powers, proof in zip(values, sets, proofs):
        passed = all(value % (2*b) == 2*(j+1)
                     for j, (value, b) in enumerate(zip(powers, MODULI), 1))
        assert passed == bool(fmpz(n).is_prime()) == proof
        prime_count += passed
        for j, value in enumerate(powers, 1):
            assert value == 2*prod(1+j*e for _, e in fmpz(n).factor())
        if n <= 170:
            assert powers[0] == 2*intertwiner_count(n, pure_vector(scale))
    print("binary coefficients, inputs, primes, binary/Proth CPU microseconds",
          4*len(values), len(values), prime_count, round(1e6*(mid-begin), 2),
          round(1e6*(end-mid)/rounds, 3))


def check_pairs():
    inputs = [(1+(k << m), 2*k) for m in (3, 5, 7)
              for k in range(2, min(1 << m, 320 >> m)+1, 3)]
    inputs.extend([(25, 1), (49, 3), (65, 1), (125, 1), (175, 6), (185, 1)])
    for n, scale in inputs:
        assert gcd(n, 6*scale) == 1
        assert all(pow(-scale, (int(p)-1)//2, int(p)) == 1 for p, _ in fmpz(n).factor())
    work = positives = 0
    start = process_time()
    for n, scale in inputs:
        count, size = pairs(n, scale)
        short = intertwiner_count(n, pure_vector(scale))
        work += size
        # With all factors >=5 and n<5^5, the reduced primorial 6 suffices.
        base = ordinary_count(scale)
        assert base > 0 and n < 5**5
        assert short == sum(n % d == 0 for d in range(1, n+1))
        assert count == 4*n*base*short
        if scale > 1:
            assert count == 2*n*base*binary_sum(n, scale)
        passed = (count-8*n*base) % (8*6*base) == 0
        assert passed == bool(fmpz(n).is_prime())
        positives += passed
    print("literal pairs, examples, primes, CPU seconds", work, len(inputs), positives,
          round(process_time()-start, 4))


def check_ternary():
    maximum = 250_000
    theta = theta_polynomial(maximum, 1)
    scaled = theta_polynomial(maximum, 3)
    coeff = (theta*scaled*scaled).truncate(maximum+1)
    for value in range(1, 1001):
        assert coeff[value] == ordinary_count(value) == fast_count(value)
    assert all(coeff[value] > 0 for value in range(1, maximum+1, 3))
    checks = 0
    for p in range(5, isqrt(maximum)+1):
        if not fmpz(p).is_prime():
            continue
        square = p*p
        for value in range(1, maximum//square+1):
            legendre = pow(-value, (p-1)//2, p)
            if legendre == p-1:
                legendre = -1
            correction = p*coeff[value//square] if value % square == 0 else 0
            assert coeff[value*square] == (p+1-legendre)*coeff[value]-correction
            checks += 1
    print("ternary recurrence checks", checks)


def check_fixed_binary(modulus):
    maximum = 400_000
    theta = theta_polynomial(maximum, 1)
    scaled = theta_polynomial(maximum, 58)
    coeff = (theta*scaled).truncate(maximum+1)
    passed = 0
    for s in range(1, isqrt((maximum-1)//58)+1):
        n = 1+58*s*s
        tau = prod(e+1 for _, e in fmpz(n).factor())
        assert coeff[n] == 2*tau
        prime = int(coeff[n]) % (4*modulus) == 4
        assert prime == bool(fmpz(n).is_prime())
        passed += prime
    print("binary examples and primes", isqrt((maximum-1)//58), passed)


def scale_bound(maximum):
    """Bound the largest circle count by trying ordered exponent partitions."""
    budget = maximum//3
    primes = []
    product = 1
    for q in range(5, budget+1, 4):
        if fmpz(q).is_prime():
            primes.append(q)
            product *= q
            if product > budget:
                break

    def largest(index, cap, available):
        result = 1
        for exponent in range(1, cap+1):
            available //= primes[index]
            if available == 0:
                break
            result = max(result, (exponent+1)*largest(index+1, exponent, available))
        return result

    factor = largest(0, budget.bit_length(), budget)
    # a^2 = M mod 3, so only a coprime to 3 can contribute.
    count = 2*(isqrt(maximum)-isqrt(maximum)//3)
    assert factor == 72 and count == 26_756
    return 4*factor*count


def check_power_residues():
    assert all(modulus % 900 == 0 for modulus in MODULI)
    assert (EXPONENT+63)//29 < MODULUS
    # Literal orthogonal coefficients through the fourth power on a tiny case.
    for n, scale in ((5, 1), (7, 10), (11, 7), (13, 1)):
        for j in range(1, 5):
            assert intertwiner_count(n**j, pure_vector(scale)) == j+1
    for j in range(1, 5):
        value, _ = pairs(5**j, 1)
        assert value == 4*(5**j)*ordinary_count(1)*(j+1)
    cases = [[1], [2], [1, 1], [1, 9_720_000], [1]+smooth_exponents()]
    for r in range(2, 21):
        for pos in range(r):
            es = [30*(j+1) for j in range(r)]
            for p, slot in ((2, 0), (3, pos), (5, r-1)):
                es[slot] += (30//p)*pow(30//p, -1, p)
            cases.append(es)
    for es in cases:
        residues = [prod(1+j*e for e in es) % modulus
                    for j, modulus in enumerate(MODULI, 1)]
        passed = all(a == j+1 for j, a in enumerate(residues, 1))
        assert passed == (es == [1])
        numerator = -25+sum(c*a for c, a in zip(WEIGHTS, residues))
        assert numerator % 12 == 0
        recovered = (numerator//12) % MODULUS
        assert recovered == derivative(count_by_support(es))
        if all((a-j-1) % 900 == 0 for j, a in enumerate(residues, 1)):
            assert recovered == sum(es)
    print("power moduli, exponent controls", MODULI, len(cases))


def target(linear, quadratic):
    maximum = 2*(2+3*(COUNT-1))
    bound = scale_bound(maximum)
    print("R bound, four modulus sizes", bound, [(4*bound*m).bit_length() for m in MODULI])
    print("linear modulus upper bits, binary modulus bits",
          (8*linear*bound).bit_length(), (4*quadratic).bit_length())
    start = process_time()
    for k in (29, 2+3*(COUNT-1)):
        scale = 2*k
        base = fast_count(scale)
        z = pure_vector(scale)
        assert multiply(z, (0, -z[1], -z[2], -z[3])).tolist() == [scale, 0, 0, 0]
        modulus = 8*linear*base
        residue = (1+k*pow(2, EXPONENT, modulus)) % modulus
        right_side = (8*base*residue) % modulus
        assert right_side == 8*base*((1+k*pow(2, EXPONENT, linear)) % linear)
        print("k, z, ternary scale, modulus bits, comparison low word",
              k, z, base, modulus.bit_length(), right_side % (1 << 64))
    print("two known sides CPU seconds", round(process_time()-start, 4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions to run the checks")
    linear = primorial_bound(28, 34, 9511)
    quadratic = primorial_bound(63, 29, 10337)
    check_pairs()
    check_ternary()
    check_fixed_binary(quadratic)
    check_power_residues()
    check_binary_powers()
    target(linear, quadratic)
