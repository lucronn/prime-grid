"""Check the prime-product screen using exact bounds and independent small examples."""

from fractions import Fraction
from itertools import combinations
from math import comb, factorial, gcd, prod

from flint import fmpz, fmpz_poly

from proth_eta import COUNT, EXPONENT
from proth_eta_band34 import LIVE


def signed_binomial(top, k):
    return (-1)**(k & 1)*comb(top-1, k)


def extract(modulus, value, rounds):
    partial = gcd(modulus, value-1)
    complement = modulus//partial
    for _ in range(rounds):
        complement = complement*complement % modulus
    return modulus//gcd(modulus, complement)


def bounds():
    prime_min = 1 << 34
    digits = 120
    assert 2+3*(COUNT-1) < 1 << 28
    assert EXPONENT > 48_000+384
    assert EXPONENT+28 < 34*(1 << 24)
    assert 360*(digits+12)+1-EXPONENT < -4800
    small = Fraction(prime_min+1, 2*prime_min)**digits + Fraction(2, 1 << 4800)

    h = 2048
    pairs = (h-1)*(h-2)//2
    assert Fraction(1, h)+Fraction(1+pairs, prime_min) < Fraction(1, 1024)
    assert EXPONENT > 360*17+2+4800
    repeated = Fraction(1, prime_min**4)+Fraction(1, 1024**13)+Fraction(1, 1 << 4800)

    h = 1 << 120
    inv_length = Fraction(1, 1 << 383)
    inv_prime = Fraction(1, 1 << 360)
    middle = inv_prime + (1+2*inv_length)/h + inv_length
    middle += ((1+2*inv_length)*inv_prime+inv_length)*((h-1)*(h-2)//2)
    largest = Fraction(1, 1 << (48_000-384))
    assert max(small, repeated, middle, largest) < Fraction(1, 1 << 119)
    total = Fraction(LIVE*(EXPONENT+28), 34 << 119)
    assert total < Fraction(1, 1 << 73)
    print("Small, repeated, middle upper bounds", *(float(v) for v in (small, repeated, middle)))
    print("Union bound", float(total))


def local_checks():
    """Compare partial stripping at every depth, including p-divisible t."""
    strips = windows = 0
    for p, e, u in ((3, 4, 5), (5, 3, 2), (7, 2, 3), (11, 1, 19)):
        modulus = p**e*u
        for t in (1, 2, p, p*p):
            top = t*modulus
            valuation = e+{1: 0, 2: 0, p: 1, p*p: 2}[t]
            for k in range(modulus):
                value = signed_binomial(top, k)
                for s in range(1, valuation+1):
                    q = p**s
                    reduced = signed_binomial(top//q, k//q)
                    assert (value-reduced) % p**(valuation-s+1) == 0
                    strips += 1
            for s in range(valuation-e+1, valuation+1):
                m = top//p**s
                power = p**(valuation-s+1)
                for start in range(0, min(m, modulus//p**s+1), p):
                    good = {j for j in range(start, min(start+p, m))
                            if signed_binomial(m, j) % power == 1}
                    for gap in range(1, p):
                        assert sum(j+gap in good for j in good) <= gap-1
                    windows += 1
    print("Stripped binomial residues and child windows", strips, windows)


def batches():
    """Use exact binomials on small, pairwise coprime batches and test both gcd paths."""
    exact = partials = saturated = misses = 0
    for w, pool in ((16, (17, 33, 49, 65)), (32, (33, 65, 97, 161)), (64, (65, 129, 193))):
        for size in (1, 2):
            for group in combinations(pool, size):
                modulus = prod(group)
                assert all(gcd(a, b) == 1 for a, b in combinations(group, 2))
                want = prod(n for n in group if fmpz(n).is_prime())
                assert modulus//gcd(modulus, factorial(w-1)) == want
                factors = [int(p)**e for n in group if not fmpz(n).is_prime()
                           for p, e in fmpz(n).factor()]
                for t in range(1, 7):
                    for k in range(w//2, w):
                        a = signed_binomial(t*modulus, k)
                        raw = gcd(modulus, a-1)
                        result = extract(modulus, a, 3)
                        assert raw % want == result % want == 0
                        assert (result == want) == all((a-1) % q for q in factors)
                        partials += raw != result
                        saturated += result == want and raw != result
                        misses += result != want
                        exact += 1
    assert saturated > 0 and misses > 0
    print("Trials, partials, recovered by saturation, toy misses", exact, partials, saturated, misses)


def readout():
    width = 587
    offset = EXPONENT % width
    assert offset == 115 and 4*(offset+28) < width
    ring = (1 << width)-1
    radix = 1 << offset
    # Include both endpoints and multipliers with repeated low bits.
    sample = [2+3*i for i in (0, 1, 9, 14, 739, COUNT-2, COUNT-1)]
    checked = 0
    for size in range(5):
        for group in combinations(sample, size):
            product = prod(1+h*pow(2, EXPONENT, ring) for h in group) % ring
            coeff = [(product >> (offset*j)) % radix for j in range(size+1)]
            assert coeff[0] == 1 and product >> (offset*(size+1)) == 0
            for j in range(1, size+1):
                assert coeff[j] == sum(prod(part) for part in combinations(group, j))
            polynomial = fmpz_poly([(-1)**j*coeff[j] for j in range(size+1)][::-1])
            roots = sorted(int(root) for root, multiplicity in polynomial.roots()
                           for _ in range(multiplicity))
            assert roots == list(group)
            checked += 1
    print("Round trips through 587-bit readout", checked)


if __name__ == "__main__":
    bounds()
    local_checks()
    batches()
    readout()
