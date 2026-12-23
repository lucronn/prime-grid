"""Exact sign, scaled common queries, and terminal depth checks for the binary family."""

from fractions import Fraction
from math import comb, factorial, gcd, lcm, prod
from random import Random

from flint import fmpz, fmpz_poly

from proth_binary_aligned import odd_lcm
from proth_binary_phase import first_odd_x
from proth_binary_syndrome import decode, parity_word, split_lcm, tag


def signed(s):
    return s if s % 4 == 3 else -s


def sign_checks():
    counts = [0, 0, 0]
    heights = set()
    for m in range(7, 53):
        for s in range(1, 100, 2):
            a = 1 + 4*s*s
            first = first_odd_x(m, a, 1)
            for x in range(first, 2200, 2*a):
                if x*x+a >= 1 << (m-1):
                    break
                w = 1 + (x << (m-2))
                radix = 2*w-1
                # At full size s is smooth and every prime dividing s divides W.
                if gcd(s, radix) != 1:
                    continue
                e = w*(w-1)
                n = 1 + 4*e//a
                assert e % a == 0 and n*a == radix**2 + 4*s*s
                prime = bool(fmpz(n).is_prime())
                z = signed(s)
                value = pow(2, e//2, n)
                assert gcd(2*z*value-radix, n) == (n if prime else 1)
                assert gcd(radix*value+2*z, n) == (n if prime else 1)
                assert (pow(2, (n-1)//4, n) == n-1) == prime
                counts[0 if not prime else 1 if z < 0 else 2] += 1

                # Find the first B=2^r for which the two coefficient bounds hold.
                r = (2*(m-1) + 2*(x.bit_length()-1))//3
                while ((x << (m-r)) >= (1 << r)
                       or (x*x << (2*m-2-2*r)) + a >= (1 << r)):
                    r += 1
                h = m-1-r
                if h < 1:
                    continue
                y = pow(2, e >> h, n)
                heights.add(h)
                end = pow(y, 1 << (h-1), n)
                assert end == value
                if prime:
                    assert pow(y, 1 << h, n) == n-1
                    assert pow(y, 1 << (h+1), n) == 1
    assert min(counts) > 0
    # Deliberately leave the smooth family. The unit condition matters.
    m, x, s = 13, 17, 3
    w = 1+(x << (m-2))
    e = w*(w-1)
    n = 1 + 4*e//(1+4*s*s)
    assert gcd(s, 2*w-1) == 3 and gcd((2*w-1)*pow(2, e//2, n)+2*s, n) == 3
    print("Composite, negative sign, positive sign:", *counts)
    print("Early cuts tested:", min(heights), max(heights))


def polynomials(x, length):
    """Return 2^(2 length-1) times P(x), Q(x) using the relation w^2=x."""
    even, odd = 1, 0
    for j in range(length):
        constant = 2-8*j
        even, odd = constant*even + x*odd, even + constant*odd
    return even, 2*odd


def local_pair(s, length, b):
    p, q = polynomials(4*s*s, length)
    scale = 1 << (2*length-1)
    assert p % scale == q % scale == 0
    p //= scale
    q //= scale
    z = signed(s)
    assert p%2 == q%2 == 1 and (2*(p+z*q)) % (1 << b) == 0
    for u in (z, -z):
        assert (p+u*q) << (length-1) == prod(u+1-4*j for j in range(length))
    return p, q


def mask_degree():
    """Test the Newton bound on the first eligible slopes and the attaining mask."""
    def valuation(n):
        assert n
        return (n & -n).bit_length()-1

    assert max(j+valuation(factorial(j)) for j in range(96)) == 184
    assert 96+valuation(factorial(96)) == 190
    values = []
    for j in range(97):
        z = 4*j-1
        assert signed(abs(z)) == z and 1+4*z*z < 10**7
        p, q = local_pair(abs(z), 96, 192)
        values.append(p+z*q)
        if j == 0:
            opposite = p+q
            assert valuation(opposite) == 1
    differences = []
    while values:
        differences.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]
    assert differences[:-1] == [0]*96
    assert valuation(differences[96]) == 191
    half_binomial = Fraction(1)
    recovered = Fraction(0)
    for j, coefficient in enumerate(differences):
        recovered += coefficient*half_binomial
        half_binomial *= Fraction(1-2*j, 2*(j+1))
    assert recovered == opposite
    second = 96*(-189*differences[96]+4*differences[95])
    assert valuation(second) == 196
    assert second == -sum(4*j-1 for j in range(96))*differences[96]
    u = fmpz_poly([0, 1])
    product = prod(u+1-4*j for j in range(96))
    first_terms = (u+1)**96-4*sum(range(96))*(u+1)**95
    assert all(c%128 == 0 for c in (product-first_terms).coeffs())
    expected = [valuation(comb(96, j)) for j in range(97)]
    assert max(expected) == 6
    assert [valuation(int(c)) for c in product.coeffs()] == expected
    print("Newton bound and leading valuations:", 96, valuation(differences[96]), valuation(second))


def query_checks(b, length, width, trials_per_case):
    rng = Random(20261219)
    m, k = 390, 176
    base = 1 << b
    height = 2*(m+k-1)
    spacing = 1 << (height-width)
    slopes = [1, 3, 9]
    modulus = 32045*int(odd_lcm(37))**2
    initial = first_odd_x(m, modulus, 1 << k)
    trials = exact = extra = true_hits = 0
    for j in (0, 47, 243, 281):
        x = initial+2*modulus*j
        w = 1 + (x << (m-2))
        e = w*(w-1)
        radix = 2*w-1
        y = radix*radix
        d = [y+4*s*s for s in slopes]
        numbers = [v//(1+4*s*s) for s, v in zip(slopes, d)]
        truth = {i for i, n in enumerate(numbers, 1) if fmpz(n).is_prime()}
        assert len(truth) <= 2
        joint = 2*lcm(*d)
        v = radix*pow(2, e//2, joint) % joint
        global_p, global_q = polynomials(-y, length)
        shift = b+2*length-1
        assert (y-1) % (1 << shift) == 0
        factor = (y-1) >> shift
        pairs = [local_pair(s, length, b) for s in slopes]
        phases = [radix*pow(2, e//2, n) % n for n in numbers]
        assert all(v%n == c for c, n in zip(phases, numbers))
        for index in range(trials_per_case):
            seed = rng.randrange(base)
            if b == 192:
                q = (175 << 88)+1
                scale = height-126
                if index < 2:
                    seed = index*(base-1)
            else:
                q = rng.choice([101, 103, 107, 109])
                scale = height-64
            t = (rng.randrange(1, q) << scale)//q
            multiplier = (y-1)*t-seed*factor*global_q
            offset = 2*seed*factor*global_p
            start = (multiplier*v+offset) % joint - spacing
            word = parity_word(start, d) ^ parity_word(start+2*spacing, d)
            matches = set()
            independently = 0
            for i, (s, n, denominator) in enumerate(zip(slopes, numbers, d), 1):
                a = 1+4*s*s
                assert a*n == denominator and multiplier % a == offset % a == 0
                p, coeff = pairs[i-1]
                c = phases[i-1]
                # Evaluate the local formula independently of the joint power.
                local = -t*c+seed*((n-1)//base)*(2*p-coeff*c)
                assert (multiplier*c+offset-a*local) % denominator == 0
                if i in truth:
                    assert (c+2*signed(s)) % n == 0
                left = (a*local-spacing) % denominator
                if left+2*spacing >= denominator:
                    matches.add(i)
                    independently ^= tag(i)
            assert word == independently and truth <= matches
            if len(matches) <= 2:
                assert set(decode(word)) == matches
            trials += 1
            true_hits += len(truth)
            extra += len(matches-truth)
            exact += matches == truth
    assert true_hits > 0
    print("Width, draws, exact sets, extra hits, true hits:", width, trials, exact, extra, true_hits)


def local_sieve():
    limit, small = 101, 11
    m = 720
    common = int(odd_lcm(limit))
    step = 2*int(split_lcm(limit)[1])*int(odd_lcm(small))
    initial = first_odd_x(m, 32045*common**2, 1 << 300)
    slopes = [s for s in range(1, limit, 2) if common % (1+4*s*s) == 0]
    checks = forbidden = 0
    for p in range(3, limit+1, 2):
        if not fmpz(p).is_prime():
            continue
        bad = set()
        for j in range(p):
            w = 1 + ((initial+j*step) << (m-2))
            for s in slopes:
                a = 1+4*s*s
                assert w % a == 0
                n = 1+4*(w//a)*(w-1)
                if p <= small:
                    assert n % p == 1
                elif p % 4 == 1:
                    assert (n%p == 0) == (a%p == 0 and 4*(w//a)%p == 1)
                    if n % p == 0:
                        bad.add(j)
                elif (2*w-1) % p == 0:
                    bad.add(j)
                else:
                    assert n % p
                checks += 1
        assert len(bad) <= limit//p+2
        forbidden += len(bad)
    assert forbidden
    print("Scaled local congruences, forbidden residue classes:", checks, forbidden)


def resultant_checks():
    # The norm of the correct signed relation is the cyclotomic polynomial.
    var = fmpz_poly([0, 1])
    checks = 0
    for m, x, s in ((22, 509, 1), (22, 509, 3), (26, 389, 1)):
        w = 1 + (x << (m-2))
        e = w*(w-1)
        a = 1+4*s*s
        p = 1+4*e//a
        assert w%a == 0 and fmpz(p).is_prime()
        i = (2*w-1)*pow(2*s, -1, p)%p
        sign = signed(s)//s
        assert i*i%p == p-1
        for h in range(2, 9):
            y = pow(2, e >> h, p)
            degree = 1 << (h-1)
            assert pow(y, degree, p) == sign*i%p
            cyclo = var**(2*degree)+1
            assert cyclo.resultant(cyclo) == 0
            # A shorter relation can encode a particular input in its constant.
            # Its nonzero resultant then contains that input's prime.
            for power in (1, degree//2, degree-1):
                c = (pow(y, power, p)-x)%p
                scale = 1 << (m-1)
                real = scale*(var**power-c)+1
                norm = real**2+4*s*s
                assert norm.degree() < 2*degree and norm(y)%p == 0
                determinant = cyclo.resultant(norm)
                assert determinant and determinant%p == 0
                checks += 1
    print("Nonzero shorter resultants with a selected input as divisor:", checks)


def bounds():
    m, k, limit, small = 125_000_000, 41_096_440, 10_000_000, 65536
    height = 2*(m+k-1)
    r = (height+2)//3
    h = m-1-r
    assert (r, h) == (110_730_960, 14_269_039)
    assert m-r+k+1 < r and height-2*r == r-2
    assert 58 < r-1
    assert ((1 << 74)+1)**2 < 2**149
    full = odd_lcm(limit)
    low = odd_lcm(small)
    step = 2*split_lcm(limit)[1]*low
    period = full//low
    assert full % low == 0 and small**2 > limit
    sizes = step.bit_length(), period.bit_length(), (step*period).bit_length()
    assert sizes == (7_304_677, 14_330_389, 21_635_065)
    copies = 19_461_300
    assert sizes[2]+copies <= k-75
    assert (64090*full**2).bit_length() < k-75
    upper = 200_000_000
    assert 20*(upper+2*small) < small**2
    assert limit < 256*small
    assert 2*(Fraction(upper, small)+2*8) < 6200
    entropy = sizes[1]-1+copies-6200
    assert entropy == 33_785_488
    d = h-1
    assert 2**40*(2**40+2) < 2**81
    assert 2**83+m+30 < 2**84
    assert height-58 > 2**28
    exponent = 24 + 5_100_000 + 27 + h + d + 85 - 28 - entropy
    assert exponent < -147_300
    print("Step bits, period bits, product bits:", *sizes)
    print("Entropy lower bound, cut, depth, joint exception exponent:", entropy, h, d, exponent)

    b, length = 192, 96
    valuation = (factorial(length) & -factorial(length)).bit_length()-1
    assert length+2+valuation >= b
    assert m > b+2*length-1 and 46+1+28 < b-1
    assert upper+4*length < 2**28
    local_bits = 28*length
    assert b+local_bits+58-height < -500_000
    assert (height-126)+(b-1)-height >= 65
    assert 29+58-126 == -39
    assert (height-126+96)//95 <= (332_192_946+96)//95
    failure = (2**23-1)*Fraction(4742, 10**13)
    assert failure < Fraction(3978, 10**6)
    print("Any composite near-hit upper bound:", float(failure))
    for s in [1, 3, 5, 9, 11, 79_305_961, 126_226_683, 199_999_973]:
        p, q = local_pair(s, length, b)
        assert max(abs(p), abs(q)).bit_length() <= local_bits
    print("Precision, degrees, local bit bound:", b, length//2, length//2-1, local_bits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    bounds()
    sign_checks()
    local_sieve()
    mask_degree()
    query_checks(12, 6, 8, 128)
    query_checks(192, 96, 33, 16)
    resultant_checks()
