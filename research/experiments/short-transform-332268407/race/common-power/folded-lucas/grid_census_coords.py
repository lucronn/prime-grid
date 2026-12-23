"""Recover the oriented Mersenne norm and compare two low-word calculations."""
from math import gcd
from time import process_time

from flint import ctx, fmpz

from grid_census_gauss import target


def jacobi(a, modulus):
    return int(fmpz(a).jacobi(modulus))


def coordinates(p, bits=None):
    """Use Newton sums for the quadratic-residue factor at 2."""
    h = p//2
    epsilon = (-1)**h
    d = epsilon*p
    degree = h if bits is None else min(bits, h)
    signs = [epsilon*jacobi(n, p) for n in range(1, degree+1)]
    us, vs = [2], [0]
    a, b = 1, 0
    for j in range(1, degree+1):
        # The coefficient of z^j is (U_j + V_j sqrt(d))/2.
        u = sum(us)-d*sum(value*s for value, s in zip(reversed(vs), signs))
        v = sum(vs)-sum(value*s for value, s in zip(reversed(us), signs))
        assert u % (2*j) == v % (2*j) == 0
        us.append(u//(2*j))
        vs.append(v//(2*j))
        assert (us[-1]-vs[-1]) % 2 == 0
        a += us[-1] << (j-1)
        b += vs[-1] << (j-1)
    if bits is None:
        return epsilon*a, epsilon*b
    return (epsilon*a) % (1 << bits), (epsilon*b) % (1 << bits)


def logarithm_words(p, bits):
    """Compute the normalized 2-adic logarithm in the integral basis 1, w."""
    h = p//2
    epsilon = (-1)**h
    d = epsilon*p
    modulus = 1 << (bits+1)
    assert p > 2*(bits+1)

    def multiply(x, y):
        # w=(1+sqrt(d))/2, so w^2=w+(d-1)/4.
        a, b = x
        c, e = y
        return (a*c+(d-1)//4*b*e) % modulus, (a*e+b*c+b*e) % modulus

    def add_multiple(x, y, k):
        return tuple((a+k*b) % modulus for a, b in zip(x, y))

    def trace(n):
        # Use Euler's criterion on the small prime p for independent signs.
        value = pow(n, h, p)
        assert value in (1, p-1)
        sign = epsilon*(1 if value == 1 else -1)
        return -(1+sign)//2, sign

    def scale(exponent, denominator):
        shift = (denominator & -denominator).bit_length()-1
        return (1 << (exponent-shift))*pow(denominator >> shift, -1, modulus)

    one = (1, 0)
    base = trace(1)
    power = one
    logarithm = (0, 0)
    for n in range(1, 2*(bits+1)+1):
        power = multiply(power, base)
        term = add_multiple(power, trace(n), -1)
        logarithm = add_multiple(logarithm, term, scale(n, n))
    assert all(c % 4 == 0 for c in logarithm)
    reduced = tuple(c//4 for c in logarithm)
    value = power = one
    factorial = 1
    for j in range(1, bits+1):
        power = multiply(power, reduced)
        factorial *= j
        value = add_multiple(value, power, scale(2*j, factorial))
    u, v = multiply(add_multiple(one, base, -2), value)
    assert v % 2 == 0
    return epsilon*(u+v//2) % (1 << bits), epsilon*(v//2) % (1 << bits)


def shifted_sign(d, r, s, u):
    discriminant = r*r*d-s*s
    odd = abs(u)//(u & -u)
    correction = -1 if discriminant < 0 and u < 0 else 1
    return correction*jacobi(discriminant, odd)


def controls():
    count = primes = checks = zeros = 0
    for p in range(5, 600, 2):
        if not fmpz(p).is_prime():
            continue
        count += 1
        d = (-1)**(p//2)*p
        modulus = (1 << p)-1
        primes += int(fmpz(modulus).is_prime())
        a, b = coordinates(p)
        minus_gauss = int(target(p, fmpz(modulus)))
        assert gcd(a, b) == 1 and a*a-d*b*b == modulus
        assert (a-b*minus_gauss) % modulus == 0 and a % p == 1
        sign = jacobi(2, p)
        assert (b-sign) % 4 == 0 and (a % 4 == 0) == (d % 8 == 1)
        assert jacobi(a, modulus) == jacobi(b, modulus) == sign
        for bits in (4, 16, 64):
            words = coordinates(p, bits)
            assert words == (a % (1 << bits), b % (1 << bits))
            if p > 2*(bits+1):
                assert logarithm_words(p, bits) == words
        for r in range(11):
            for s in range(-15, 16):
                u = r*a+s*b
                if gcd(r, s) != 1 or u == 0:
                    continue
                actual = jacobi(u, modulus)
                assert actual == shifted_sign(d, r, s, u)
                assert actual == sign*jacobi(s+r*minus_gauss, modulus)
                if actual == 0:
                    assert gcd(r*r*d-s*s, modulus) > 1
                    if r*r+s*s < p:
                        assert d < 0 and abs(s) == 1 and r % 4 == 0
                        assert modulus % (r*r*p+1) == 0
                checks += 1
                zeros += int(actual == 0)
    print("Exponents, prime and composite Mersennes", count, primes, count-primes)
    print("Linear sign checks, zero symbols", checks, zeros)


def zero_test():
    p, r = 1459, 8
    modulus = (1 << p)-1
    a, b = coordinates(p)
    q = r*r*p+1
    assert fmpz(p).is_prime() and fmpz(q).is_prime() and modulus % q == 0
    assert jacobi(r*a-b, modulus) == 1 and jacobi(r*a+b, modulus) == 0
    assert (r*a+b) % q == 0 and (r*a-b) % q != 0
    print("Positive control p, r, q", p, r, q)
    assert (1 << 22)**2 * 999_999_999 + (1 << 37)**2 < 1 << 75


def large_words():
    for p in (332211157, 332268407, 337223773):
        assert fmpz(p).is_prime()
        a, b = coordinates(p, 64)
        assert logarithm_words(p, 64) == (a, b)
        d = (-1)**(p//2)*p
        assert (a*a-d*b*b+1) % (1 << 64) == 0
        print(p, f"{a:016X}", f"{b:016X}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    zero_test()
    before = process_time()
    large_words()
    print("CPU seconds for three large pairs, total", process_time()-before, process_time()-start)
