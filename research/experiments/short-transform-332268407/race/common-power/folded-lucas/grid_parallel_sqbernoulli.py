"""Localized Bernoulli readout and sharp truncation checks on the smooth grid."""
from math import comb, factorial, gcd, prod
from time import process_time

from flint import ctx, fmpq, fmpq_series, fmpz

from grid_parallel_sqcross import S, T
from grid_parallel_sqraw import HEIGHT, LAST, raw_product


def floor(x):
    return x.numerator//x.denominator


def mod(x, modulus):
    return (int(x.numerator) % modulus)*pow(int(x.denominator), -1, modulus) % modulus


def weights(binary, ternary, address):
    modulus = binary*ternary*address
    left = (1 - binary*address*pow(binary*address, -1, ternary)) % modulus
    right = (1 - ternary*address*pow(ternary*address, -1, binary)) % modulus
    assert (left % binary, left % ternary, left % address) == (1, 0, 1)
    assert (right % binary, right % ternary, right % address) == (0, 1, 1)
    return modulus, left, right


def five_local(n, q):
    """(q^n-1)B_n modulo 5^13. n is exact or reduced modulo 4*5^20."""
    assert n >= 16 and n % 4 == 0 and q % 5
    modulus = 5**14
    b = 0
    for j in range(15):
        scalar = mod(5**j*fmpq.bernoulli(j), modulus)
        inner = sum(pow(i, n-j, modulus) for i in range(1, 5))
        b += comb(n, j)*scalar*inner
    value = b*(pow(q, n, modulus)-1) % modulus
    assert value % 5 == 0
    return value//5


def target():
    start = process_time()
    p = raw_product(HEIGHT, LAST, 14)
    # Independent full-grid loop reported in grid_parallel_sqraw.py.
    assert p == 2165612811322806316808605743258667214109979 % 5**14
    scale = pow(p, -1, 5**14)
    while gcd(scale, 6) != 1:
        scale += 5**14
    assert scale == 14_738_587_619
    modulus, left, right = weights(2**22, 3**14, 5**13)
    print("Word bits, modulus, weights", modulus.bit_length(), modulus, left, right)
    print("Raw P mod 5^14, scale", p, scale)
    period = 4*5**20
    residues = []
    for a, b in ((S-1, T-1), (332_192_810, T-1), (332_192_810, 209_590_330)):
        n = pow(2, a, period)*pow(3, b, period) % period
        residues.append(five_local(n, p))
        assert five_local(n, p*scale) == 0
    print("Raw regulated residues mod 5^13, adjusted all zero", residues)
    print("Target local CPU seconds", round(process_time()-start, 5))


def reduced():
    """Actual Bernoulli rationals with small thresholds s=4 and t=3."""
    powers = (72, 576, 15_552)
    bernoulli = [fmpq.bernoulli(n) for n in powers]
    modulus, left, right = weights(4, 3, 5)
    assert (modulus, left, right) == (60, 21, 16)
    options = (193, 577, 163, 487)
    for mask in range(16):
        marks = [p for i, p in enumerate(options) if mask >> i & 1]
        two = [p for p in marks if p in options[:2]]
        three = [p for p in marks if p in options[2:]]
        raw = 13**2*37*prod(marks)
        q = fmpz(raw)**5
        values = [(q**n-1)*b for n, b in zip(powers, bernoulli)]
        first, second = values[1]-values[0], values[2]-values[1]
        assert first.denominator == prod(two)
        assert second.denominator == prod(three)
        word = left*first+right*second
        tail = sum(fmpq(left, p) for p in two)+sum(fmpq(right, p) for p in three)
        assert tail < fmpq(1, 2) and (word-tail).denominator == 1
        decoded = int(-floor(word+fmpq(1, 2)) % modulus)
        assert decoded % 4 == len(two) and decoded % 3 == len(three)
        assert decoded % 5 == sum(pow(p, -1, 5) for p in marks) % 5
        for n, b in zip(powers, bernoulli):
            assert five_local(n, raw) == mod((fmpz(raw)**n-1)*b, 5**13)
    print("Exact reduced masks and local checks", 16, 48)


def coefficients(q, degree, end):
    """Cut the input polynomial only. Invert and differentiate at full precision."""
    ctx.cap = end+2
    g = fmpq_series([fmpq(comb(q-1, j), j+1) for j in range(degree+1)])
    z = fmpq_series([1, 1])
    h = z*z.log()*g.derivative()/g
    return [h[j]*factorial(j) for j in range(end+1)]


def stirling():
    """Independent signed Stirling transform and reciprocal identity."""
    total = 0
    for q in (3, 15, 35, 169, 13*37*73):
        values = coefficients(q, min(64, q-1), 64)
        ordinary = [0, fmpq(q-1, 2)]
        ordinary += [(q**k-1)*fmpq.bernoulli(k) for k in range(2, 65)]
        signed = [1]
        for k in range(1, 65):
            signed = [0]+[signed[j-1]-(k-1)*signed[j] for j in range(1, k)]+[1]
            assert values[k] == sum(a*b for a, b in zip(signed, ordinary))
            pole = fmpq(1, k+1) if q % (k+1) == 0 and fmpz(k+1).is_prime() else 0
            assert (values[k]-pole).denominator == 1
            reflected = sum(comb(k-1, j-1)*(factorial(k)//factorial(j))*values[j]
                            for j in range(1, k+1))
            assert values[k]-(-1)**k*reflected == (q-1)*(-1)**(k-1)*factorial(k-1)
            total += 1
    bad = coefficients(15, 2, 53)
    assert bad[17].denominator == 3 and bad[53].denominator == 9
    print("Stirling and reflection checks", total)


def prefix():
    primes = (97, 157, 277, 337, 397)
    q = 13**2*37*prod(primes)
    cuts = (80, 95, 96, 155, 156, 275, 276, 335, 336, 395, 396, 419)
    counts = []
    comparisons = 0
    for cut in cuts:
        values = coefficients(q, cut, 419)
        for k in range(96, 420, 12):
            pole = fmpq(1, k+1) if k+1 in primes and k <= cut else 0
            assert (values[k]-pole).denominator == 1
            comparisons += 1
        selected = [p for p in primes if p-1 <= cut]
        for exponent, expected in ((1, len(selected)), (2, sum(selected))):
            word = sum(pow(k+1, exponent, 25)*values[k] for k in range(96, 420, 12))
            assert mod(word, 25) == 0
            decoded = int(-floor(word+fmpq(1, 2)) % 25)
            assert decoded == expected % 25
            if exponent == 1:
                counts.append(decoded)
    print("Checked band entries and decoded counts", comparisons, counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    target()
    reduced()
    stirling()
    prefix()
    print("CPU seconds", round(process_time()-started, 4))
