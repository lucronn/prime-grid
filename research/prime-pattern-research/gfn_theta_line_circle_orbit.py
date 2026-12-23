"""Shared ideal orbits, a binary prime value and small exact controls."""

from decimal import Decimal as D
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, gcd, isqrt, prod

from gfn_theta_line_circle_joint import FORMS, norm_count, split
from gfn_theta_line_lift_price import BITS, DAY, PANEL, TARIFF, YEAR, Y
from gfn_theta_line_linear import EXECUTION, FLOOR, rate
from structure import primes_through


def local_ordinary(dim, e, completely_split):
    if not completely_split:
        return 0 if e % 2 else comb(dim//2 + e//2 - 1, e//2)
    return comb(dim + e - 1, e)


def local_corrected(dim, e, completely_split):
    return sum((-1)**j * comb(dim//2, j) *
               local_ordinary(dim, e-2*j, completely_split)
               for j in range(min(dim//2, e//2)+1))


@lru_cache(None)
def primitive_power(k, e):
    """[t^e] ((1+t)/(1-t))^k by counting the nonempty boxes."""
    if e == 0:
        return 1
    return sum(comb(k, occupied) * 2**occupied * comb(e-1, occupied-1)
               for occupied in range(1, min(k, e)+1))


def orbit_checks():
    for dim in (2, 4, 8, 16, 256):
        for e in range(1, 81):
            assert local_corrected(dim, e, False) == 0
            value = local_corrected(dim, e, True)
            assert value == primitive_power(dim//2, e) and value % dim == 0
    # Coprimality with every translate forces a singleton set of colors.
    for dim in (2, 4, 8):
        for mask in range(1, 1 << dim):
            chosen = {i for i in range(dim) if mask >> i & 1}
            good = all(chosen.isdisjoint(i ^ h for i in chosen) for h in range(1, dim))
            assert good == (len(chosen) == 1)
        for length in range(1, 5):
            orbits = {tuple(color ^ colors[0] for color in colors)
                      for colors in product(range(dim), repeat=length)}
            assert len(orbits) == dim**(length-1)
    pair = {0, 1}
    assert {a ^ 1 for a in pair} == pair
    assert local_ordinary(256, 2, True) % 256 == 128
    p, q = 2753, 6689
    controls = [(p,), (p, p), (p, q), (3, 3, p), (5, 5, q), (13, 13, p)]
    rows = []
    for factors in controls:
        n = prod(factors)
        row = [norm_count(n, disc) for disc in FORMS]
        rows.append(row)
        admissible = all(split(r, disc) for r in factors for disc in FORMS)
        orbit_count = 256**(len(set(factors))-1) if admissible else 0
        assert prod(row) == orbit_count
    assert prod(map(sum, zip(*rows))) != sum(map(prod, rows))
    print("Joint rows, normalized product", len(rows), list(map(prod, rows)))


def coefficient(j, bits):
    odd = j // (j & -j)
    return ((-2)**(j-1) // (j & -j) * pow(odd, -1, 2**bits)) % 2**bits


def multiply(a, b, mod):
    """Dirichlet convolution on the odd positive indices."""
    result = [0]*len(a)
    for i in range(1, len(a), 2):
        if a[i]:
            for j in range(1, (len(a)-1)//i + 1, 2):
                result[i*j] += a[i]*b[j]
    return [v % mod for v in result]


def linear(mod, *terms):
    total = [0]*len(terms[0][1])
    for factor, row in terms:
        for i in range(1, len(total), 2):
            total[i] += factor*row[i]
    return [v % mod for v in total]


def byte(x):
    square = multiply(x, x, 256)
    fourth = multiply(square, linear(256, (1, square), (2, x)), 256)
    top = multiply(linear(256, (1, fourth), (7, x)),
                   linear(256, (-16, fourth), (16, square), (32, x)), 256)
    return linear(256, (1, top), (30, fourth), (31, square), (1, x))


def blocks(x, bits, degree, squares=None):
    unit = [0]*len(x)
    unit[1] = 1
    modulus = 2**bits
    powers = [unit, x]
    for _ in range(3):
        powers.append(multiply(powers[-1], x, modulus))
    coefficients = {}
    for j in range(4):
        series = powers[j]
        for index in range(degree, j-1, -1):
            if index % 4 == j:
                coefficients[index] = series
            if squares is not None and index > j:
                series = multiply(series, squares, modulus)
    result = None
    for block in range(degree//4, -1, -1):
        terms = [(coefficient(j, bits), coefficients[j])
                 for j in range(max(1, 4*block), min(4*block+3, degree)+1)]
        if result is not None:
            terms.append((1, multiply(result, powers[4], modulus)))
        result = linear(modulus, *terms)
    return result


def circles():
    limit = 4096
    ordinary, primitive, squares = ([0]*(limit+1) for _ in range(3))
    for x in range(1, isqrt(limit)+1, 2):
        squares[x*x] = 1
        for y in range(2, isqrt(limit-x*x)+1, 2):
            n = x*x+y*y
            ordinary[n] += 1
            primitive[n] += gcd(x, y) == 1
    assert multiply(primitive, squares, 256) == ordinary
    compact = byte(primitive)
    canonical = blocks(primitive, 8, 8)
    differences = [n for n in range(1, limit+1, 2) if compact[n] != canonical[n]]
    assert differences and all(isqrt(n)**2 == n for n in differences)
    print("Square circuit differences", differences)
    exact = blocks(primitive, 24, 24)
    shortened = blocks(primitive, 24, 14)
    exact25 = blocks(primitive, 25, 25)
    shortened25 = blocks(primitive, 25, 15)
    lifted25 = blocks(ordinary, 25, 15, squares)
    direct25 = shortened25
    for _ in range(15):
        direct25 = multiply(direct25, squares, 2**25)
    assert lifted25 == direct25

    # Homogeneous lift evaluated without gcd by integer convolutions.
    unit = [0]*(limit+1)
    unit[1] = 1
    square_powers = [unit]
    for _ in range(8):
        square_powers.append(multiply(square_powers[-1], squares, 256))
    homogeneous = [0]*(limit+1)
    power = unit
    for j in range(1, 9):
        power = multiply(power, ordinary, 256)
        term = multiply(power, square_powers[8-j], 256)
        homogeneous = linear(256, (1, homogeneous), (coefficient(j, 8), term))

    expected = [0]*(limit+1)
    for p in primes_through(limit):
        if p % 4 != 1:
            continue
        n, e = p, 1
        while n <= limit:
            expected[n] = pow(e, -1, 2**25)
            n *= p*p
            e += 2
    lifted = multiply(square_powers[-1], expected, 256)
    for start, stop in ((1, 2048), (2049, 4096)):
        count = misses = aliases = 0
        for n in range(start, stop, 2):
            if isqrt(n)**2 == n:
                continue
            assert compact[n] == expected[n] % 256 and exact[n] == expected[n] % 2**24
            assert exact25[n] == expected[n] and shortened25[n] == expected[n]
            assert homogeneous[n] == lifted[n]
            count += 1
            misses += homogeneous[n] != compact[n]
            aliases += shortened[n] != expected[n] % 2**24
        print("First index, nonsquares, homogeneous changes, shortened changes",
              start, count, misses, aliases)
    assert homogeneous[45] == 8 and compact[45] == 0
    assert compact[125] == pow(3, -1, 256)


def ordered(profile, degree):
    """Recover coefficients from independent local products by binomial inversion."""
    terms = [prod(primitive_power(k, e) for e in profile) for k in range(degree+1)]
    answers = []
    for j in range(1, degree+1):
        value = sum((-1)**(j-k)*comb(j, k)*terms[k] for k in range(j+1))
        assert value % 2**j == 0
        answers.append(value//2**j)
    return answers


def profiles():
    for bits, short in ((8, 6), (23, 14), (24, 14), (25, 15)):
        mod = 2**bits
        first = [coefficient(j, bits) for j in range(1, bits+1)]
        tests = 0
        for size in range(2, 33):
            rows = [(1,)*size, (size-1, 1)]
            if size >= 3:
                rows.append((2,)+(1,)*(size-2))
            if size >= 4:
                rows.append((3,)+(1,)*(size-3))
            for row in rows:
                terms = ordered(row, bits)
                assert sum(a*b for a, b in zip(first, terms)) % mod == 0
                low = sum(a*b for a, b in zip(first[:short], terms)) % mod
                if row[0] <= 3:
                    assert low == 0
                tests += 1
        for depth, row in ((bits, (bits-1, 1)), (short, (2,)+(1,)*(short-2))):
            terms = ordered(row, depth)
            missing = sum(a*b for a, b in zip(first[:depth-1], terms)) % mod
            assert missing
            print("Bits, depth, preceding residue", bits, depth, missing)
        assert sum(a*b for a, b in zip(first[:short], ordered((bits-1, 1), bits))) % mod
        print("Profile cases", tests)
    risk = PANEL*(Fraction(".000000001196679")**2 + Fraction(1, 2**190))
    eighth = PANEL*(Fraction(1, 7*Y**7) + Fraction(1, 2**190))
    assert risk < Fraction("7.77e-12") and eighth < Fraction(1, 2**160)
    print("Panel h>1 upper, eighth-power upper", float(risk), float(eighth))
    wheel = 2**25
    slots = 2**23
    endpoint = Fraction(1, 2**192)
    assert 166_096_418 + 192 < 171_700_000
    square = 2*Fraction("1.25506")/(wheel*25*Fraction(".69314")) - Fraction(2063689, wheel**2)
    bad = slots*(square**2 + endpoint)
    ordinary = slots*(1/(Fraction(".031")*wheel*(171_700_000-384)*Fraction(".69314")) + 2*endpoint)
    assert bad < Fraction("5.177e-11") and bad + ordinary < Fraction("6.782e-8")
    print("25-bit h>1 upper, ordinary extra", float(bad), float(ordinary))


def prices():
    proof = 2*TARIFF*(2*BITS-112_000_000)
    print("Proof seconds, remaining", proof, YEAR-75*DAY-2*proof)
    for n, b, risk in ((PANEL, 26, D("3.396e-8")), (2**23, 25, D("6.782e-8"))):
        debit = EXECUTION + D("1.2")**2/(2**b-1) + D(2)**-128
        for rho in (D(1), D(".99")):
            mean = n*rate(b, rho)
            assert mean <= D("1.2") and (-D("1.2")).exp() > D("1.2")**3/6
            score = 1-(-mean).exp()-mean**4/24-debit-risk
            assert score > FLOOR
            print("Bits, density, two-reply floor after both risks", b, rho, round(score, 12))


if __name__ == "__main__":
    orbit_checks()
    circles()
    profiles()
    prices()
