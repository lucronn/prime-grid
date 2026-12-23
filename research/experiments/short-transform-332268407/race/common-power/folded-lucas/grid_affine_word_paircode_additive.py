"""A common two-term norm test on the product grid. Only small tests use the full power."""
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import mpz

from grid_affine_word_paircode import BITS, D, K, P, SEED, common, make_pairs, multiplier


def phase(order):
    """Evaluate (1-z^-1)^((3^f-1)/order) in the factor where 1+sqrt(-2)=0."""
    g = order // 8
    f = 2*g
    assert order & (order-1) == 0 and 16 <= order <= 1 << 18
    # v=z^g satisfies v^2=1-v, hence v^3=2v-1.
    def reduce(coefficients):
        a, b, c, d = coefficients.reshape(4, g)
        return np.concatenate((a+c-d, b-c+2*d)) % 3

    def multiply(left, right):
        # Exact carry-free convolution. The largest coefficient is at most 4*f.
        x = mpz.from_bytes(left.astype("<u4").tobytes(), "little")
        y = x if left is right else mpz.from_bytes(right.astype("<u4").tobytes(), "little")
        packed = (x*y).to_bytes(2*f*4, "little")
        return reduce(np.frombuffer(packed, dtype="<i4"))

    one = np.zeros(f, dtype=np.int32)
    one[0] = 1

    def power(base, exponent):
        if not exponent:
            return one
        result = base
        for bit in bin(exponent)[3:]:
            result = multiply(result, result)
            if bit == "1":
                result = multiply(result, base)
        return result

    # z^-1=z^(2g-1)+z^(g-1) follows from z^(2g)+z^g=1.
    x = one.copy()
    x[g-1] = x[f-1] = 2
    value = one
    n = 1
    residue = 3
    indices = np.arange(f, dtype=np.int64)
    while n < f:
        # If 3^n=mA+r then floor(3^(2n)/m)=(3^n+r)A+floor(r^2/m).
        positions = (indices*residue) % order
        lifted = np.zeros(2*f, dtype=np.int32)
        lifted[positions % (2*f)] = np.where(positions >= 2*f, -value, value)
        tail, next_residue = divmod(residue*residue, order)
        value = multiply(reduce(lifted), power(value, residue))
        if tail:
            value = multiply(value, power(x, tail))
        residue = next_residue
        n *= 2
    assert residue == 1
    index = int(np.flatnonzero(value)[0]) % g
    assert np.count_nonzero(value) == bool(value[index]) + bool(value[index+g])
    v0, v1 = 1, 0
    for i in range(8):
        if (v0, v1) == (value[index], value[index+g]):
            return i*g+index
        v0, v1 = v1, (v0-v1) % 3
    raise AssertionError("Power is not an m-th root")


def phases(order):
    j = phase(order)
    t = (pow(3, order//4, order**2)-1)//order
    other = (order//2-t-j) % order
    assert (j % 8, other % 8) == (5, 6)
    return j, other


def shortest(order, j, other):
    # Minimize the larger of the two numerator and denominator norms.
    inv = pow(j, -1, order)
    best = (order//2, order//2, 0)
    for b in range(order//2+1):
        if b > best[0]:
            break
        a = (order//2-b*other)*inv % order
        for signed in (a, a-order):
            cost = max(abs(signed), b, abs(signed+b))
            best = min(best, (cost, signed, b))
    return best


def check_field(order, j, other):
    """Direct polynomial powering identifies both symbols at small levels."""
    z = nmod_poly([0, 1], 3)
    g = order//8
    t = (3**(2*g)-1)//order
    for sign, target in ((1, j), (-1, other)):
        polynomial = z**(2*g)+sign*z**g-1
        inverse = pow(z, order-1, polynomial)
        for b in (1, -1):
            expected = pow(b*z, target, polynomial)
            assert pow(1-b*inverse, t, polynomial) == expected


def lucas(index, modulus):
    """Return twice the real part of (1+sqrt(-2))^index, using its norm 3."""
    x, y, norm = mpz(2), mpz(2), mpz(1)
    for bit in bin(index)[2:]:
        middle = (x*y-2*norm) % modulus
        if bit == "1":
            x, y = middle, (y*y-6*norm) % modulus
            norm = 3*norm*norm % modulus
        else:
            x, y = (x*x-2*norm) % modulus, middle
            norm = norm*norm % modulus
    return x


def norm_polynomial(a, b, exponent, modulus):
    """Norm of U^max(a,0) V^b + U^max(-a,0) for b >= 0."""
    u, v = max(a, 0), max(-a, 0)
    paired = min(u, b+v)
    odd = abs(u-b-v)
    three = mpz(3)
    return (pow(three, (u+b)*exponent, modulus) + pow(three, v*exponent, modulus)
            + pow(three, paired*exponent, modulus)*lucas(odd*exponent, modulus)) % modulus


def batches():
    totals = [0, 0, 0, 0, 0]
    for order in (16, 32, 64, 128):
        degree = order//2
        j, other = phases(order)
        cost, a, b = shortest(order, j, other)
        assert (a*j+b*other) % order == order//2 and a % 2 == 0
        for k in range(order.bit_length()+1, order.bit_length()+9):
            # Each group uses a single T. All u are odd, coprime to 3 and < 2^(k-1).
            groups = [(1, 5, 7, 11), (13, 17, 19, 23)] if order <= 32 else [(1, 5)]
            for values in groups:
                bases = [u << k for u in values]
                labels = [base**degree+1 for base in bases]
                assert all(n < 1 << (2*(k*degree-order.bit_length()+2)) for n in labels)
                exponent = (prod(values) << k)**degree//order
                modulus = prod(map(mpz, labels))
                answer = norm_polynomial(a, b, exponent, modulus)
                prime_product = 1
                for base, n in zip(bases, labels, strict=True):
                    prime = bool(fmpz(n).is_prime())
                    root = (pow(base, order//8, n)+pow(base, 3*order//8, n)) % n
                    assert root*root % n == n-2
                    u = pow(mpz(1+root), exponent, n)
                    v = pow(mpz(1-root), exponent, n)
                    if prime:
                        prime_product *= n
                        z = base if base % 3 == 1 else -base
                        assert u == pow(z, j, n) and v == pow(z, other, n)
                        totals[1 if base % 3 == 1 else 2] += 1

                    def evaluate(x, y):
                        return (pow(x, max(0, a), n)*pow(y, b, n)+pow(x, max(0, -a), n)) % n

                    direct = evaluate(u, v)*evaluate(v, u) % n
                    assert direct == answer % n
                    assert gcd(direct, n) == (n if prime else 1)
                    totals[0] += 1
                    if prime and (evaluate(u, v) == 0) != (evaluate(v, u) == 0):
                        totals[3] += 1
                assert gcd(modulus, answer) == prime_product
                totals[4] += 1
    print("Labels, primes by sign, single vanishing orientations, batches", totals)


def production(j, other):
    order = 2*D
    assert (j, other) == (90_861, 123_606)
    assert shortest(order, j, other) == (360, -360, 236)
    assert 360*j-236*other == 27*(order//2)
    # Independently enumerate all differences inside the triangular support.
    for sign in (0, 1):
        hits = set()
        for b in range(361):
            for a in range(-360, 361-b):
                if (a or b) and (a*(j+sign*order//2)+b*other) % (order//2) == 0:
                    hits.add((a, b))
        assert hits == {(-360, 236)}
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    assert K >= order.bit_length()+1 and common(pairs) % 2
    assert multiplier(pairs, (1 << BITS)-1) < 1 << (K-1)
    assert multiplier(pairs, 0).bit_length()+K-1 >= 2534
    ctx.prec = 128
    log_t = D*arb(common(pairs) << K).log()/arb(2).log()-18
    squares = [int((log_t+arb(n).log()/arb(2).log()).floor().unique_fmpz())
               for n in (360, 596, D)]
    assert squares == [473_239_342, 473_239_343, 473_239_351]
    print("Binary squares at 360T, 596T, DT", squares)
    print("Shortest opposite-phase relation", shortest(order, j, other))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    for h in range(4, 10):
        order = 1 << h
        check_field(order, *phases(order))
    batches()
    production(*phases(2*D))
    print("CPU seconds", process_time()-start)


