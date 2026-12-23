"""Check integer eliminants, a common factorial, and the resulting rounding code."""

from math import gcd, isqrt, lcm, prod
from random import Random

from flint import ctx, fmpq, fmpq_poly, fmpz, fmpz_poly

from proth_divisor_order import M, Q, WHEEL, WIDTH, family
from proth_divisor_odds import products


Y = fmpz_poly([0, 1])
CASES = (
    (4, ()), (4, (7,)), (4, (13,)),
    (6, (7,)), (6, (13,)), (6, (19,)), (6, (31,)),
    (8, (7,)), (8, (13,)), (8, (7, 13)), (8, (7, 19)),
    (10, (13,)), (10, (31,)), (12, (43,)), (14, (7,)),
)


def strip(integer, scale):
    """Remove the entire part supported on prime divisors of scale."""
    while (common := gcd(integer, scale)) > 1:
        integer //= common
    return integer


def totient(h, primes):
    return prod(p-1 for p in primes if h % p == 0)


def eliminant(monic, other):
    """The unique reduced inverse has the smallest possible denominator."""
    unit, u, v = fmpq_poly(monic).xgcd(fmpq_poly(other))
    assert monic[monic.degree()] == 1 and unit == 1
    assert u*monic + v*other == 1 and v.degree() < monic.degree()
    assert v.denom() % u.denom() == 0
    return int(v.denom())


def check_polynomials(m, primes):
    w = prod(primes)
    B = 1 << m
    inputs = {h: 1+B*h for h in products(primes)}
    modulus = lcm(*inputs.values())
    F = Y**w + 1
    G = fmpz_poly([1])
    for p in primes:
        quotient, remainder = divmod(F, Y**(w//p)+1)
        assert not remainder
        G *= p*p - (p-1)*quotient
    L = w + B*G
    expected = prod((w*n)**totient(h, primes) for h, n in inputs.items())
    assert F.resultant(L) == expected
    assert eliminant(F, L) == w*w*modulus

    # The primitive projector acting on the powers of -Y has Ramanujan coefficients.
    inverse = fmpz_poly()
    for h, n in inputs.items():
        coeff = [(-1)**i * prod(p-1 if i % p == 0 else -1 for p in primes if h % p == 0)
                 for i in range(w)]
        inverse += fmpz_poly(coeff)*(modulus//n)
    assert (L*inverse - w*w*modulus) % F == 0

    for p in primes:
        h = min((a for a in inputs if a % p), key=lambda a: gcd(p, modulus//inputs[a]))
        assert (modulus//inputs[h] - modulus//inputs[p*h]) % p != 0
        difference = fmpz_poly.cyclotomic(2*p*h) - fmpz_poly.cyclotomic(2*h)**(p-1)
        assert all(int(c) % p == 0 for c in difference)

    # Compress X^B to a variable before reversing the nonmonic substitution.
    if B*w > 850:
        return 0
    scales = {1, w, inputs[1], prod(inputs.values())}
    for scale in scales:
        T = fmpz(12*scale**2)**(B//2)*Y
        F_rev = fmpz_poly(F(T).coeffs()[::-1])
        L_rev = fmpz_poly(L(T).coeffs()[::-1])
        actual = strip(eliminant(F_rev, L_rev), 12*scale)
        assert actual == strip(w*w*modulus, scale)
    return len(scales)


def payload(j, radix):
    return 1 + radix*j + radix**2*j*j


def decode(residue, radix, q):
    """Return an exact count and, up to two hits, their positions."""
    count = residue % radix
    if count > 2:
        return count, None
    total = residue//radix % radix
    if count < 2:
        labels = [total] if count else []
    else:
        squares = residue//(radix*radix)
        delta = (2*squares - total*total) % q
        root = int(fmpz(delta).sqrtmod(q))
        labels = sorted((total+sign*root)*pow(2, -1, q) % q for sign in (-1, 1))
    assert len(set(labels)) == count and all(0 <= j < radix//2 for j in labels)
    assert sum(payload(j, radix) for j in labels) % (radix**2*q) == residue
    return count, labels


def check_factorial(m, primes):
    w = prod(primes)
    B = 1 << m
    N = B*w
    inputs = [1+B*h for h in products(primes)]
    powers = [fmpz(n)**(N//(n-1)) for n in inputs]
    fact = fmpz.fac_ui(N)
    prime_labels = [j for j, n in enumerate(inputs)
                    if all(n % d for d in range(2, isqrt(n)+1))]
    target = prod(inputs[j] for j in prime_labels)
    all_powers = prod(powers)
    assert all_powers//fact.gcd(all_powers) == target
    multiplier, remainder = divmod(w*fact, all_powers//prod(inputs))
    assert not remainder and multiplier.gcd(target) == 1
    assert multiplier % (prod(inputs)//target) == 0
    assert strip(w*w*lcm(*inputs), int(multiplier)) == target

    # Use a small coding modulus to check actual rounding where the error fits.
    radix = 2*len(inputs)
    q = next(p for p in (3, 5, 7, 11, 13, 17, 19, 23)
             if p > radix and all(n % p for n in inputs))
    mask = radix**2*q
    assert fact % mask == 0
    correction = value = fmpq(0)
    for j, (n, power) in enumerate(zip(inputs, powers, strict=True)):
        weight = n*payload(j, radix) % mask
        value += fmpq(weight*fact, power)
        if j in prime_labels:
            correction += fmpq(weight, n)
            assert fact//(power//n) % n == n-1
        else:
            assert fact % power == 0
    integer = value + correction
    assert integer.denom() == 1
    count, labels = decode(int(integer.numer() % mask), radix, q)
    assert count == len(prime_labels) and (labels == prime_labels if count <= 2 else labels is None)
    if correction < fmpq(1, 2):
        assert (value.numer()*2 + value.denom())//(2*value.denom()) == integer.numer()
        return 1
    return 0


def target_checks():
    primes = family()
    assert len(primes) == WIDTH == 26
    assert prod(primes).bit_length() == 3225 and max(primes) < 2**125
    assert all((p-1) % (WHEEL*Q) == 0 for p in primes)
    assert WHEEL*Q > 2**38
    assert gcd(1+pow(2, M, WHEEL*Q), WHEEL*Q) == 1
    assert 2*125*3225 < 3*519**2
    triples = 3**WIDTH
    assert triples*(2150+519) - 2*38*(triples-1) < 4*649*triples
    for size in (1 << WIDTH, 23_816_454, 23_671_234):
        lower = M*size - 649*triples
        print("inputs, minimum bytes, conditional PB/s",
              size, (lower+7)//8, lower*(M-1)/(4*27_022_998*10**15))
    radix = 1 << (WIDTH+1)
    mask = radix**2*Q
    common = (1+pow(2, M, mask)) % mask
    assert mask.bit_length() == 82 and gcd(common, mask) == 1
    rng = Random(9058)
    checks = 0
    for size in range(7):
        for _ in range(32):
            selected = sorted(rng.sample(range(1 << WIDTH), size))
            weighted = 0
            for j in selected:
                h = prod(p for i, p in enumerate(primes) if j >> i & 1)
                n = (1+h*pow(2, M, mask)) % mask
                assert n == common
                weight = common*payload(j, radix) % mask
                weighted += weight*pow(n, -1, mask)
            count, result = decode(weighted % mask, radix, Q)
            assert count == size and result == (selected if size <= 2 else None)
            checks += 1
    print("planted projection controls", checks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    ctx.threads = 1
    substitutions = sum(check_polynomials(m, factors) for m, factors in CASES)
    rounded = sum(check_factorial(m, factors) for m, factors in CASES)
    print("resultants, eliminants and factorials", len(CASES))
    print("base substitutions, actual short-mask roundings", substitutions, rounded)
    target_checks()
