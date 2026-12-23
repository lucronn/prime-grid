"""Integer comparisons for reflected prime-power progressions, tested at small conductors."""

from fractions import Fraction
from math import factorial
from statistics import median
from time import process_time

from flint import acb, arb, ctx, dirichlet_char, fmpq_poly, fmpz, fmpz_poly

from proth_cm58wrapkernel import M


def modulus(n):
    return fmpz_poly([1] + [0]*(n-1) + [1])


def indices(f):
    """Represent every odd residue modulo f uniquely as sign * 5**j."""
    result = {}
    a = 1
    for j in range(f//4):
        result[a] = j, 1
        result[f-a] = j, -1
        a = 5*a % f
    assert len(result) == f//2
    return result


def bernoulli_sum(f, s, table, mixed):
    """Integer polynomial for the primitive Bernoulli sum with the common denominator cleared."""
    conductor = 3*f if mixed else f
    degree = f//8
    coeffs = [0]*degree
    bern = fmpq_poly.bernoulli_poly(s).numer()
    scaled = fmpz_poly([c*conductor**(s-i) for i, c in enumerate(bern.coeffs())])
    for a in range(1, conductor//4, 2):
        if mixed and a % 3 == 0:
            continue
        j, sign = table[a % f]
        weight = sign*(1 if a % 3 == 1 else -1) if mixed else 1
        # Combine a, -a, a + F/2, -a + F/2 before folding X**degree = -1.
        value = 2*(scaled(a)-scaled(conductor//2-a))
        if s == 2:
            assert value == 12*conductor*(conductor//4-a)
        coeffs[j % degree] += weight*value*(1 if j < degree else -1)
    if not mixed:
        assert all(coeffs)
    return fmpz_poly(coeffs)


def relative_norm(poly, degree, group_size):
    """Take the norm over each successive square root, in Z[X]/(X**degree + 1)."""
    while group_size > 1:
        coeffs = poly.coeffs()
        even = fmpz_poly(coeffs[::2])
        odd = fmpz_poly(coeffs[1::2])
        degree //= 2
        group_size //= 2
        poly = (even*even - (odd*odd).left_shift(1)) % modulus(degree)
    return poly


def ratio(m, b, s, check=False):
    """Return numerator, denominator and the lookup for the final monomial shift."""
    assert m >= 5 and m % 2 == 1 and s >= 2 and s % 2 == 0
    q = 1 << m
    d = 2 << b
    size = q//4
    f = q*d
    table = indices(f)
    pure = bernoulli_sum(f, s, table, False)
    mixed = bernoulli_sum(f, s, table, True)
    a = relative_norm(pure, f//8, size)
    den = relative_norm(mixed, f//8, size)
    if check and b == 0:
        assert pure.resultant(modulus(size)) == a[0]
        assert mixed.resultant(modulus(size)) == den[0]
    c = table[3][0] % d
    euler = 1 - 3**(s*size)*fmpz_poly([0, 1])**c
    num = 3**(size//2)*euler*a % modulus(d//2)
    return num, den, table


def shift(m, b, r, table):
    q = 1 << m
    j, sign = table[(1+r*q) % (q << (b+1))]
    t, rem = divmod(j, q//4)
    assert sign == 1 and rem == 0
    return t


def score(b, t, num, den):
    delta = (num-den).left_shift(t) % modulus(1 << b)
    return sum(x*y for x, y in zip(delta.coeffs(), den.coeffs()))


def evaluate(poly, z):
    value = acb(0)
    for coeff in reversed(poly.coeffs()):
        value = value*z + coeff
    return value


def check_level(m, b, s):
    """Compare exact folded norms with a separate interval calculation on all even characters."""
    q = 1 << m
    d = 2 << b
    f = q*d
    size = q//4
    num, den, table = ratio(m, b, s, check=True)
    logs = []
    for e in range(1, d, 2):
        z = (acb(0, -2*e)*arb.pi()/d).exp()
        logs.append((z, (evaluate(num, z)/evaluate(den, z)).log()))
    rows = []
    for j in range(1, 3*f, 2):
        if j % 3 == 0:
            continue
        chi = dirichlet_char(3*f, j)
        if chi(1+3*f//2).real < 0 and chi(-1).real > 0:
            rows.append((chi, chi.l(s).log()))
    assert len(rows) == f//4
    bern_den = fmpq_poly.bernoulli_poly(s).denom()
    scale = (2*factorial(s)*bern_den/(2*arb.pi())**s)**(2*size) * (3*f)**((2*s+1)*size)
    zeta_upper = 1 + arb(2)**(-s) + arb(2)**(1-s)/(s-1)
    bound = size*zeta_upper*(arb(q-1)**(-s)+arb(q)**(-s))
    worst = 0.0
    correct = 0
    for r in range(2, 3*d//2, 3):
        u = 1 + r*q
        t = shift(m, b, r, table)
        reference = sum(chi(u).conjugate()*v for chi, v in rows)*4*q**s/f
        rebuilt = sum(z**t*v for z, v in logs)*4*q**s/f
        assert abs(rebuilt-reference) < arb(2)**(-100) and reference.imag.contains(0)
        approx = 2*q**(s-1)*score(b, t, num, den)/scale
        error = abs(reference-approx)
        assert error < 8*q**(s-1)*bound**2*(2*bound).exp()
        worst = max(worst, float(error))
        correct += int(approx*reference.real > 0)
    print("m, b, s, comparisons, matching signs, max score error", m, b, s, d//2, correct, worst)


def locate(m, s):
    r = 2
    for b in range(3):
        num, den, table = ratio(m, b, s)
        if score(b, shift(m, b, r, table), num, den) < 0:
            r += 3 << b
    return 1 + (r << m), ((24-r) << m) - 1


def brute(m):
    return [n for k in range(2, 24, 3) for n in (1+(k << m), ((24-k) << m)-1)
            if fmpz(n).is_prime()]


def benchmark():
    exponents = (5, 7, 9, 11)
    for s in (2, 30):
        timings = []
        for _ in range(3):
            start = process_time()
            pairs = [locate(m, s) for m in exponents]
            middle = process_time()
            primes = [brute(m) for m in exponents]
            timings.append((middle-start, process_time()-middle))
        hits = [sorted(set(pair) & set(all_primes)) for pair, all_primes in zip(pairs, primes)]
        assert all(hits)
        print("s, terminal pairs, verified primes", s, pairs, hits)
        print("Median CPU ms for 12 comparisons versus all 64 candidates",
              *(round(1000*median(t), 6) for t in zip(*timings)))
    for m in exponents:
        a, c, _ = ratio(m, 0, 2)
        print("Root m, input length, raw numerator and denominator bits",
              m, 1 << (m-2), a[0].bit_length(), c[0].bit_length())


def bounds():
    assert M == 332_192_807 and M % 31 == 0 and pow(2, M+2, 167) == 1
    assert (1+2*pow(2, M, 97)) % 97 == (1+5*pow(2, M, 7)) % 7 == 0
    assert (M*arb(2).log() + arb(6).log())/arb(10).log() > 100_000_000
    for s, b, bits in ((2, 54, 116), (30, 27, 860)):
        zeta_upper = 1 + Fraction(1, 2**s) + Fraction(1, (s-1)*2**(s-1))
        two_tails = zeta_upper*(1+Fraction(2**40, 2**40-1)**s)
        assert two_tails < 4 and 4+bits < (s-1)*M
        floor = Fraction(1, (3 << 26)**s * 2**b) - Fraction(1, 2**bits)
        assert floor > two_tails/(3 << b)**s
        print("s, splits, tolerance bits, margin ratio", s, b, bits, float(floor*(3 << b)**s/two_tails))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 336
    start = process_time()
    for case in ((5, 0, 2), (5, 1, 2), (5, 2, 2), (7, 0, 2), (5, 1, 4), (5, 0, 30), (5, 1, 30)):
        check_level(*case)
    benchmark()
    bounds()
    print("CPU seconds", round(process_time()-start, 5))
