"""Jump Cartier sections of finite divisor bands and check the shared label series."""

from math import factorial, isqrt, prod
from time import process_time

from flint import ctx, fmpz, nmod_poly


X = nmod_poly([0, 1], 2)
ONE = X**0
EXPONENT = 332_192_807
CUTOFF = 17_180_787_200


def channels(rows):
    """Keep the original divisor a at every level admitting another square root."""
    pairs = [(a, a) for a in rows]
    while pairs:
        yield [a for a, _ in pairs]
        pairs = [(a, isqrt(b)) for a, b in pairs if isqrt(b)**2 == b]


def denominator(rows):
    polynomial = prod((1+X**a for a in rows), start=ONE)
    return polynomial // polynomial.gcd(polynomial.derivative())


def joint(rows):
    denominators = [denominator(group) for group in channels(rows)]
    q = ONE
    for part in denominators:
        q *= part // part.gcd(q)
    return q, [(q//part)*part.derivative() for part in denominators]


def inverse(value, q):
    common, multiplier, _ = value.xgcd(q)
    assert common == ONE
    return multiplier % q


def split(poly):
    coeffs = poly.coeffs()
    return nmod_poly(coeffs[::2], 2), nmod_poly(coeffs[1::2], 2)


def jump(exponent, q, numerators):
    """Use one inverse-Frobenius power for the entire vector of numerators."""
    if exponent == 0:
        return numerators
    even, odd = split(q)
    root = even*inverse(odd, q) % q
    assert (root**2-X) % q == 0
    current = root
    for bit in bin(exponent)[3:]:
        current = current.compose_mod(current, q)
        if bit == "1":
            even, odd = split(current)
            current = (even+root*odd) % q
    factor = X*inverse(current, q) % q
    return [factor*num % q for num in numerators]


def stepwise(exponent, q, num):
    for _ in range(exponent):
        num = nmod_poly((num*q).coeffs()[::2], 2)
    return num


def label_section(q, numerators):
    lift, remainder = divmod(q.compose(X**3), q)
    assert not remainder
    return [nmod_poly((num*lift).coeffs()[2::3], 2) for num in numerators]


def emit(q, numerators, count):
    reciprocal = q.inverse_series_trunc(count)
    return [num.mul_low(reciprocal, count) for num in numerators]


def direct_progressions(rows, exponent, count):
    values = []
    for group in channels(rows):
        out = [0]*count
        for a in group:
            power = pow(2, exponent, a)
            first = -(1+2*power)*pow(3*power, -1, a) % a
            for t in range(first, count, a):
                out[t] ^= 1
        values.append(nmod_poly(out, 2))
    return values


def check_complete():
    for m, count in ((3, 18), (5, 5)):
        last = 1+((2+3*(count-1)) << m)
        rows = list(range(7, last//4+1, 6))
        q, start = joint(rows)
        masks = emit(q, label_section(q, jump(m, q, start)), count)
        assert masks == direct_progressions(rows, m, count)
        for t in range(count):
            n = 1+((2+3*t) << m)
            word = sum(int(mask[t]) << j for j, mask in enumerate(masks))
            divisors = [a for a in range(2, n) if n % a == 0]
            expected = (len(divisors)//2) % 2
            for j in range(1, 4):
                expected |= (sum(n % (a**(1 << j)) == 0 for a in divisors) % 2) << j
            assert word == expected
            assert (word == 0) == bool(fmpz(n).is_prime())
            if n == 425:
                assert word == 2
    q, start = joint([7, 49])
    assert q.degree() == 49 and denominator([7, 49]).degree() == 42
    masks = emit(q, label_section(q, jump(5, q, start)), 9)
    assert [int(mask[8]) for mask in masks] == [0, 1]  # 833 = 7^2 * 17
    print("Complete small decisions", 23, "joint denominator control", q.degree())


def binary_rank(polynomials):
    pivots = {}
    for poly in polynomials:
        word = sum(int(b) << j for j, b in enumerate(poly.coeffs()))
        while word:
            high = word.bit_length()-1
            if high not in pivots:
                pivots[high] = word
                break
            word ^= pivots[high]
    return len(pivots)


def check_rank():
    rows = [a for a in range(7, 50, 6) if a % 5]
    q, start = joint(rows)
    phi49 = (X**49+1)//(X**7+1)
    factor = phi49.factor()[1][0][0]
    assert factor.degree() == 21 and q % factor == 0
    projected = [label_section(q, jump(m, q, start))[0] % factor
                 for m in range(1, 43, 2)]
    assert binary_rank(projected) == 9
    assert len({tuple(map(int, p.coeffs())) for p in projected}) == 21
    print("Distinct projections", len(projected), "binary rank", binary_rank(projected))


def check_large_bounds():
    p = 17_180_787_223
    assert all(not fmpz(k).is_prime() for k in range(CUTOFF+1, p))
    assert fmpz(p).is_prime() and p % 3 == 1
    order = (p-1)//2
    factors = (3, 3, 137, 313, 22_259)
    assert prod(factors) == order and all(fmpz(q).is_prime() for q in factors)
    assert pow(2, order, p) == 1 and pow(2, order, p*p) != 1
    assert all(pow(2, order//q, p) != 1 for q in factors)
    assert p**3 < (1 << 37)*order**2
    h = 3*(1 << 26)-1
    assert h*64 < CUTOFF+1 < h*128
    assert (25**256 << 480) < factorial(256)
    assert 6*CUTOFF < 1 << 37
    assert (EXPONENT-6) < 34*10_000_000
    print("Large case, next prime", p, "order", order, "modular compositions",
          EXPONENT.bit_length()-1, "extra square roots", EXPONENT.bit_count()-1)


def benchmark():
    for upper in (25, 49, 97):
        rows = list(range(7, upper+1, 6))
        q, start = joint(rows)
        begin = process_time()
        linear = stepwise(1023, q, start[0])
        linear_time = process_time()-begin
        begin = process_time()
        direct = jump(1023, q, start)
        short_time = process_time()-begin
        assert direct[0] == linear
        begin = process_time()
        advanced = jump(EXPONENT, q, start)
        masks = emit(q, label_section(q, advanced), 1024)
        total_time = process_time()-begin
        begin = process_time()
        reference = direct_progressions(rows, EXPONENT, 1024)
        reference_time = process_time()-begin
        assert masks == reference
        print("Maximum a, raw degree, joint degree, first numerator weight",
              upper, sum(rows), q.degree(), sum(map(int, advanced[0].coeffs())))
        print("CPU seconds 1023 steps, 1023 jump, prize jump and labels, direct rows",
              *(round(t, 6) for t in (linear_time, short_time, total_time, reference_time)))


if __name__ == "__main__":
    ctx.threads = 1
    check_complete()
    check_rank()
    check_large_bounds()
    benchmark()
