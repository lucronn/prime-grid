"""Check discriminants of ternary pullbacks and certify all admissible small profiles."""

from collections import Counter
from itertools import product
from math import gcd, lcm

from flint import ctx, fmpz, nmod_mat, nmod_poly

from proth_eta_elliptic import CUBIC, ONE, X, pair_power, reference_prime


PERIOD = lcm(24, *(2*(3**j+s) for j in range(1, 5) for s in (-1, 1)))
LABEL_PERIOD = PERIOD // 96
SMALL_EXPONENT = 47
PRIZE_EXPONENT = 332_192_807


def profile(n, modulus):
    """Compute F_D at all roots of the squarefree modulus without expanding F_D."""
    a, b = ONE, X*0
    for digit in bin(n//2)[2:]:
        a, b = (a*a-b*b) % modulus, ((2*a+X*b)*b) % modulus
        if digit == "1":
            a, b = -b, (a+X*b) % modulus
    return (a+(X+1)*b) % modulus


def root_product(points, values):
    """Multiply values at the roots of points, with multiplicity."""
    if not points:
        return 0
    if points.degree() == 0:
        return 1
    # Each nonzero scalar in F3 is its own inverse.
    monic = points*points.leading_coefficient()
    return int(monic.resultant(values))


def check_cubics(modulus):
    controls = (17, 65, 113, 161, 209, 257, 353, 449, 545, 641, 737, 833, 929)
    for n in controls:
        a, b = pair_power(n//2)
        real = a+(X+1)*b
        assert profile(n, modulus) == real % modulus
        assert real.discriminant() == 2
        assert real*real.compose(-X) == real.compose(X**2-2)
        assert real.compose(CUBIC-2).discriminant() == 1
        signs = Counter()
        for a, b, c in product(range(3), repeat=3):
            q = X**3+a*X**2+b*X+c
            predicted = -int(real(q(a*b))) if a else -int(bool(b))
            observed = int(real.compose(q).discriminant())
            assert observed == predicted % 3
            signs[observed] += 1
        assert signs == {1: 6, 2: 18, 0: 3}
    assert sum(map(reference_prime, controls)) == 7
    print("Same 27 cubic discriminants for seven primes and six composites")


def rational_maps(degree):
    """Use one representative per common scalar, normalizing a leading coefficient."""
    for top_a, top_b in ((1, 0), (1, 1), (1, 2), (0, 1)):
        for raw in product(range(3), repeat=2*degree):
            a = nmod_poly([*raw[:degree], top_a], 3)
            b = nmod_poly([*raw[degree:], top_b], 3)
            if a.gcd(b) == ONE:
                yield a, b


def pencil_disc(a, b, degree):
    """Discriminant in U of a(U)-X*b(U), as a polynomial in X."""
    if degree == 1:
        return ONE
    c = [a[j]-X*b[j] for j in range(degree+1)]
    if degree == 2:
        return c[1]**2-c[2]*c[0]
    return c[2]**2*c[1]**2-c[3]*c[1]**3-c[2]**3*c[0]


def check_pullbacks(n, real, values):
    rational = Counter()
    for degree in range(1, 4):
        for a, b in rational_maps(degree):
            delta = pencil_disc(a, b, degree)
            assert delta.degree() <= 2*degree-2
            predicted = (-1)**degree * root_product(delta, values)
            prev, current = ONE, a+b
            square = b*b
            for _ in range(2, n//2+1):
                prev, current = current, a*current-square*prev
            assert current.degree() == degree*(n//2)
            assert current.discriminant() == predicted % 3
            rational[degree] += 1
    assert rational == {1: 24, 2: 216, 3: 1944}
    count = 0
    for degree in range(1, 7):
        for raw in product(range(3), repeat=degree):
            q = nmod_poly([*raw, 1], 3)
            critical = q.derivative()
            assert critical.degree() <= 4
            predicted = (-1)**degree * root_product(critical, values.compose(q))
            assert real.compose(q).discriminant() == predicted % 3
            count += 1
    assert count == 1092
    print(n, "rational maps", sum(rational.values()), "monic polynomials", count)


def check_index(n, real):
    """Build the actual substitution matrices in the monomial basis over F3."""
    prev, current = 2*ONE, X
    for k in range(n):
        power = ONE
        rows = []
        for _ in range(n//2):
            rows.append([int(power[j]) for j in range(n//2)])
            power = power*prev % real
        assert nmod_mat(rows, 3).det() == int(fmpz(k).jacobi(n)) % 3
        prev, current = current, (X*current-prev) % real
    print(n, "substitution determinants checked", n)


def candidate(t):
    return 1+((2+3*t) << SMALL_EXPONENT)


def check_representatives():
    assert PERIOD == 1_790_880 and LABEL_PERIOD == 18_655
    assert pow(2, PRIZE_EXPONENT, PERIOD) == pow(2, SMALL_EXPONENT, PERIOD)
    residues = set()
    representatives = {}
    largest = 0
    for start in range(LABEL_PERIOD):
        if gcd(candidate(start), PERIOD) > 1:
            continue
        for t in range(start, 1 << 26, LABEL_PERIOD):
            n = candidate(t)
            if not fmpz(n).is_prime() or fmpz(n-1).is_perfect_power():
                continue
            assert 2+3*t < 1 << SMALL_EXPONENT
            assert pow(3, n//2, n) == n-1
            residues.add(n % PERIOD)
            representatives[start] = n
            largest = max(t, largest)
            break
    assert residues == {a for a in range(65, PERIOD, 96) if gcd(a, PERIOD) == 1}
    assert len(residues) == 11_520 and largest == 1_374_491
    print("Admissible residue classes with prime representatives", len(residues),
          "largest label", largest)
    return representatives


def check_pair(modulus):
    prime, composite = candidate(67_090_001), candidate(67_108_656)
    assert prime == 28_326_234_984_964_308_336_641
    assert composite == 28_334_111_358_500_114_268_161
    assert prime % PERIOD == composite % PERIOD == 279_521
    assert fmpz(prime).is_prime() and pow(3, prime//2, prime) == prime-1
    factors = (125_775_899_783, 225_274_566_967)
    assert factors[0]*factors[1] == composite
    assert all(p > 1 << 34 and fmpz(p).is_prime() for p in factors)
    assert all(not fmpz(n-1).is_perfect_power() for n in (prime, composite))
    assert profile(prime, modulus) == profile(composite, modulus)
    print("Matched prime", prime, "composite", composite, "factors", factors)


def full_profiles(modulus, representatives):
    """Compute the 105 evaluations together for every occupied prize residue."""
    from hashlib import sha256
    from time import process_time
    from proth_eta_shift_extract import shift_mask, LIVE

    mask = shift_mask()
    started = process_time()
    counts = [0]*LABEL_PERIOD
    offsets = [[j for j in range(8) if value >> j & 1] for value in range(256)]
    for i, word in enumerate(mask):
        for bit in offsets[word]:
            counts[(8*i+bit) % LABEL_PERIOD] += 1
    assert sum(counts) == LIVE
    assert {j for j, count in enumerate(counts) if count} == set(representatives)
    elapsed = process_time()-started
    print("Profile bins, smallest and largest, CPU", len(representatives),
          min(c for c in counts if c), max(counts), round(elapsed, 5))
    started = process_time()

    def multiply(left, right):
        a, b = left
        c, d = right
        return (a*c-b*d) % modulus, (a*d+b*c+X*b*d) % modulus

    def key(pair):
        return tuple(tuple(map(int, f.coeffs())) for f in pair)

    # Find the actual period by squaring T in T^2-X*T+1=0 over the finite quotient.
    seen, powers = {}, []
    current = (0*X, ONE)
    while key(current) not in seen:
        seen[key(current)] = len(powers)
        powers.append(current)
        current = multiply(current, current)
    start = seen[key(current)]
    period = len(powers)-start
    exponent = start+(PRIZE_EXPONENT-1-start) % period
    unit = powers[exponent]
    initial = multiply(unit, unit)
    step = multiply(initial, unit)
    current = initial
    profiles = set()
    digest = sha256()
    for j, count in enumerate(counts):
        if count:
            a, b = current
            values = (a+(X+1)*b) % modulus
            vector = bytes(int(values[i]) for i in range(modulus.degree()))
            profiles.add(vector)
            digest.update(count.to_bytes(4, 'little')+vector)
            assert representatives[j] % PERIOD == (1+(2+3*j)*pow(2, PRIZE_EXPONENT, PERIOD)) % PERIOD
            if j % 509 == 1:
                assert profile(representatives[j], modulus) == values
        current = multiply(current, step)
    assert current == initial
    assert len(profiles) == 11_520
    assert (start, period, exponent) == (4, 60, 46)
    assert digest.hexdigest() == "4718c3ea76286939f6ae6f1515b0cc00147a9caa395fe6cf06b601681bb4cf7b"
    print("Power preperiod, period, selected index", start, period, exponent)
    print("Profile checksum and CPU", digest.hexdigest(), round(process_time()-started, 5))


def main():
    ctx.threads = 1
    modulus = ONE
    for j in range(1, 5):
        field = X**(3**j)-X
        modulus *= field // modulus.gcd(field)
    assert modulus.degree() == 105 and modulus.gcd(modulus.derivative()) == ONE
    check_cubics(modulus)
    for n in (17, 65):
        a, b = pair_power(n//2)
        real = a+(X+1)*b
        check_pullbacks(n, real, profile(n, modulus))
        check_index(n, real)
    check_pair(modulus)
    full_profiles(modulus, check_representatives())


if __name__ == "__main__":
    main()
