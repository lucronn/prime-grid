"""Exact checks on direct formulas for residues in the Phi_10 order proof."""

from fractions import Fraction
from json import loads
from math import gcd, isqrt, prod

from flint import ctx, fmpz, fmpz_poly

from grid_phi10_binomial import M, PHI, axes, rule
from grid_phi10_shift import HI, LO, SHIFT, eligible


def bounds():
    base = min(LO << SHIFT, prod(axes()[:4]))
    assert base == 694_797_704_281_480_178_434_048
    # E <= (5/4) * 8M * C^2 for two dense arrays. E^(w/2) must exceed B-1.
    for w, limit in ((2, 257_412_261), (4, 281)):
        assert (10*M*limit**2)**(w//2) <= base-1 < (10*M*(limit+1)**2)**(w//2)
        print("Excluded absolute coefficient bound for w", w, limit)
    units = 730_389
    assert (5*units)**4 <= (base-1)*4**4 < (5*(units+1))**4
    assert 10*M*2**160 < 2**184 < (base-1)**3
    print("Excluded unit count for w 8", units)
    print("Excluded absolute coefficient bound for sixth roots", isqrt((base-1)//(15*M)))

    smooth = [2**i * 5**j for i in range(HI.bit_length()) for j in range(HI.bit_length())
              if LO <= 2**i * 5**j <= HI]
    assert smooth == [1_250_000_000] and not eligible(smooth[0])
    values = axes()
    assert all(a % 5 for a in values)
    v2 = sorted((a & -a).bit_length()-1 for a in values)
    assert sum(v2[:4]) == 4
    print("Power-only depth floors for shift and quartets", SHIFT*M-21, sum(v2[:4])*M-21)


def energy(poly, m):
    """Average squared magnitude over primitive 10m-th roots."""
    assert poly.degree() < 5*m
    coeffs = [int(poly[i]) for i in range(5*m)]
    removed = sum(sum((-1)**k * coeffs[i+k*m] for k in range(5))**2 for i in range(m))
    return Fraction(5*sum(c*c for c in coeffs)-removed, 4)


def digits(value, base):
    coeffs = []
    while value:
        value, digit = divmod(value, base)
        coeffs.append(digit)
    return fmpz_poly(coeffs)


def norm_checks(base):
    m = 16
    z = fmpz_poly([0, 1])
    field = z**(4*m)-z**(3*m)+z**(2*m)-z**m+1
    n = int(field(base))
    assert fmpz(n).is_prime() and base % 3 == 0
    c0, c1, k, j = rule(base, 5, 11)
    seed = c0+c1*base**(k*m)
    assert pow(seed, (n-1)//32, n) == pow(base, j, n)
    assert energy(field, m) == 0 and energy(1+z**m, m) == Fraction(5, 2)
    for w in (2, 4, 8, 6):
        # For 6 test the primitive sixth-root equation of degree two.
        divisor = 6 if w == 6 else 32*w
        assert (n-1) % divisor == 0
        actual = pow(seed, (n-1)//divisor, n)
        for match in (False, True):
            if match:
                f, g = digits(actual, base), fmpz_poly([1])
            else:
                f, g = 1+z**w, 1-z**(w+1)
            assert gcd(int(g(base)), n) == 1
            e = energy(f, m)+energy(g, m)
            if w == 6:
                relation = f*f-f*g+g*g
                bound = (3*e/2)**(4*m)
            else:
                relation = f**w-z**j*g**w
                bound = e**(2*m*w)
            norm = abs(int(field.resultant(relation % field)))
            assert 0 < norm <= bound
            assert (int(relation(base)) % n == 0) == match
            if match:
                assert norm % n == 0
            else:
                assert bound < n
    print("Checked four actual and four excluded residues", base, n.bit_length(), "bits")


def extra_controls():
    # Separate from the two smaller levels. Use Python integer powers on
    # primes independently certified by the earlier orientation replay.
    primes = loads((PHI/"orientation.json").read_bytes())["primes"]
    cases = [item["base"] for item in primes if item["level"] == 6]
    assert len(set(cases)) == len(cases) == 5
    checked = 0
    for base in cases:
        x = base**32
        n = x**4-x**3+x*x-x+1
        assert base % 5
        for source in (5, 11):
            if source == 11 and base % 11 in (0, 1, 10):
                continue
            a, b, k, j = rule(base, 6, source)
            assert pow(a+b*x**k, (n-1)//64, n) == pow(base, j, n)
            checked += 1
    assert checked == 8
    print("Level 6 additional primes, power comparisons", len(cases), checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    ctx.threads = 1
    bounds()
    for base in (1488, 12624, 31776):
        norm_checks(base)
    extra_controls()
