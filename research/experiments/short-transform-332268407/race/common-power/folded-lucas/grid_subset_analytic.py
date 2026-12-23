"""Signed Bernoulli translations and interpolation for the 82-bit grid."""
from fractions import Fraction
from math import comb, gcd, prod
from time import process_time

from flint import arb, ctx, fmpq, fmpq_poly, fmpz, fmpz_poly

from grid_subset_round import BITS, COUNT, K, LIMIT, M, Q, build
from grid_strip_holdout import small_primes


def nearest(x):
    return (x+fmpq(1, 2)).floor()


def differences(w, stop):
    """Use exact polynomials in the dilation d, including d=0."""
    s = 64*w
    k = 125
    b = s % k
    u = 3*(1-fmpz(3)**(s//2))//2
    power = fmpq_poly.bernoulli_poly(s)
    poly = fmpq_poly(list(reversed(power.coeffs())))*((s-b)*u)
    pairs = [(p, s//(p-1)) for j in range(1, w+1)
             if w % j == 0 and fmpz(p := 1+64*j).is_prime()]
    den = prod(p for p, _ in pairs)
    data, rounded = [], []
    for d in list(range(stop+1))+[p for p, _ in pairs]+[den]:
        value = poly(d)
        expected = [(p, a) for p, a in pairs if d % p]
        tail = sum((fmpq(3*(a+b), p) for p, a in expected), fmpq(0))
        assert 2*tail < 1 and value-nearest(value) == tail
        assert value.q == prod(p for p, _ in expected)
        assert (nearest(value)+3*sum(a for _, a in expected)) % k == 0
        if len(data) < stop+1:
            data.append(int(den*value) % (k*den))
            rounded.append(int(nearest(value)) % k)
    for index in range(1, stop+1):
        data = [(b-a) % (k*den) for a, b in zip(data, data[1:])]
        rounded = [(b-a) % k for a, b in zip(rounded, rounded[1:])]
        diff = (-1)**(index+1)*fmpq(data[0], den)
        assert (nearest(diff)+3*sum(a for p, a in pairs if p > index)) % k == 0
        if index < min(p for p, _ in pairs):
            assert rounded[0] % 5 != 0
    print("Index, prime poles and difference orders", s, pairs, stop)


def arrangements():
    yield [(1, 0, 1)]
    yield [(1, 1, 2)]
    yield [(1, 1, 4)]
    yield [(1, 0, 3), (1, 1, 3), (1, 2, 3), (-2, 0, 1)]
    yield [((-1)**(j-1)*comb(8, j), j, 11) for j in range(1, 9)]
    # Two consecutive convergents approximate the ratio of the fifth-root cosines.
    yield [(121393, 1, 5), (46368, 2, 5), (1-121393-46368, 0, 1)]
    yield [(1, 2, 3), (-3, 1, 5), (3, 1, 7)]


def translated(terms, poly, s):
    return sum(c*fmpz(d)**s*poly(fmpq(j, d)) for c, j, d in terms)


def coefficient(terms, x):
    """Exact zero test in the cyclotomic field, then interval evaluation."""
    den = x.denominator
    weights = [0]*den
    for c, j, d in terms:
        if d % den == 0:
            a = j*x.numerator % den
            weights[a] += c
            weights[-a] += c
    if not fmpz_poly(weights) % fmpz_poly.cyclotomic(den):
        return arb(0)
    amp = sum(c*arb.cos_pi_fmpq(fmpq(2*j, den)) for j, c in enumerate(weights) if c)
    assert not amp.contains(0)
    return amp


def signed():
    n = 448
    k = 125
    u = 3*(1-fmpz(3)**(n//2))//2
    full = fmpq_poly.bernoulli_poly(n)
    half = fmpq_poly.bernoulli_poly(n//2)
    ctx.prec = 4600
    factor = -arb(fmpz.fac_ui(n))/(2*arb.pi())**n
    lower = -arb(fmpz.fac_ui(n//2))/(2*arb.pi())**(n//2)
    exact_zeros = tests = first_close = 0
    for terms in arrangements():
        assert sum(c for c, _, _ in terms) == 1
        a = translated(terms, full, n)
        b = translated(terms, half, n//2)
        assert nearest((n-n%k)*u*a) % k == k-3
        assert nearest((n-n%k)*(a-b)) % k == k-1
        frequencies = sorted({Fraction(j, d) for _, _, d in terms for j in range(1, 8*d+1)})
        table = []
        for x in frequencies:
            amp = coefficient(terms, x)
            if x.denominator == 1:
                assert amp == 2
            if amp == 0:
                exact_zeros += 1
                continue
            inverse = arb(fmpq(x.denominator, x.numerator))
            table.append((x, factor*amp*inverse**n, lower*amp*inverse**(n//2)))
        for cut in (0, 1, 2, 3, 4):
            # Keep all nonzero frequencies through cut, plus two scattered terms.
            keep = {i for i, (x, _, _) in enumerate(table) if x <= cut}
            keep.update((len(table)-1, len(table)-3))
            main = next(term for i, (_, term, _) in enumerate(table) if i not in keep)
            high = arb(a)-sum(table[i][1] for i in keep)
            low = arb(b)-sum(table[i][2] for i in keep)
            assert abs(high) > 1 and abs(high-low) > 1
            first_close += int(abs(high/main-1) < arb("0.1"))
            first_close += int(abs((high-low)/main-1) < arb("0.1"))
            tests += 2
        print("First frequency, absolute amplitude", table[0][0],
              float(abs(coefficient(terms, table[0][0]))))
    print("Exact frequency cancellations, signed residual checks, leading within 10%",
          exact_zeros, tests, first_close)


def bounds():
    """Exponent arithmetic for the large signed-approximation bound."""
    floor = M+4*COUNT*BITS
    first = M+(3*COUNT+1)*BITS
    assert floor == 332223960 and first == 332194080
    d = 83_000_000
    assert floor-3*d-2 > d+44
    assert floor-(d+1)-5-1 > 249_000_001
    assert (floor+1+d)/2+1 < 207_612_000
    assert (2*arb.pi())*arb(1).exp() < 32
    factors, _ = build()
    r = prod(factors)
    assert 2**(4*COUNT*BITS) < r**4 < 2**(4*COUNT*BITS+1)
    primorial = prod(small_primes(LIMIT))
    head = pow(2, M, primorial)*pow(r, 4, primorial) % primorial
    assert gcd(1+head, primorial) == 1
    assert (1+pow(2, M, Q)) % Q and K == Q**3
    misses = [i for i, f in enumerate(factors) if gcd(f+head, primorial) != 1]
    assert misses == [1, 10, 13, 18, 23]
    print("Top survives, one-bit omissions rejected", misses)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    differences(7, 451)
    differences(49, 64)
    signed()
    bounds()
    print("CPU seconds", process_time()-started)
