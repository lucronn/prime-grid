"""Direct conjugate-symbol checks and the GFN spin class-selection bound."""

from fractions import Fraction
from itertools import product
from math import comb, gcd, prod

from flint import fmpz
from gmpy2 import is_prime, mpz, powmod

from structure import primes_through


SMALL_PRIMES = primes_through(1 << 16)
REFERENCE_FACTORS = {
    5: (65537, 193, 22253377),
    6: (641, 6700417, 18446744069414584321),
}


def complete_factors(n, order):
    """Use only the stated progression and a certified prime residual."""
    factors = []
    for p in SMALL_PRIMES:
        if p % order != 1:
            continue
        while n % p == 0:
            factors.append(p)
            n //= p
    if n != 1:
        if not is_prime(n):
            return None
        assert fmpz(n).is_prime()
        factors.append(n)
    return factors


def small_prime_proof(n, base):
    """Certify each required prime-power order by a possibly different witness."""
    if not is_prime(n):
        return False
    support = [p for p in SMALL_PRIMES if p <= base and base % p == 0]
    remainder = base
    for p in support:
        while remainder % p == 0:
            remainder //= p
    assert remainder == 1
    missing = set(support)
    for witness in range(2, 129):
        if powmod(witness, n - 1, n) != 1:
            return False
        for p in tuple(missing):
            residue = powmod(witness, (n - 1) // p, n)
            if gcd(int(residue) - 1, n) == 1:
                missing.remove(p)
        if not missing:
            return True
    raise ArithmeticError("order witnesses exhausted")


def local_codes(base, order, p):
    assert p % order == 1
    q = mpz(p)
    root = pow(base, -1, p)
    powers = [pow(root, j, p) for j in range(order)]
    exponent = {v: i for i, v in enumerate(powers)}
    assert len(exponent) == order and pow(root, order, p) == 1
    for g in range(3, order, 2):
        # sigma_g(1-B*zeta) reduces to 1-zeta^(g-1).
        symbol = powmod(1 - powers[g-1], (q-1) // order, q)
        yield exponent[int(symbol)]


def symbols(base, order, factors):
    """Add oriented local exponents, once per occurrence of a prime ideal."""
    assert prod(factors) == base**(order // 2) + 1
    codes = [0] * (order // 2 - 1)
    for p in factors:
        for i, value in enumerate(local_codes(base, order, p)):
            codes[i] = (codes[i] + value) % order
    return tuple(codes)


def check_panel(a):
    order = 1 << a
    modulus = 1 << (a + 2 - 2*3)
    cases = {}
    composite = partial = repeated = 0
    limit = 64 if a in REFERENCE_FACTORS else 384
    for d in range(1, limit + 1):
        base = 8 * d
        n = base**(order // 2) + 1
        if a in REFERENCE_FACTORS:
            if d == 1:
                factors = REFERENCE_FACTORS[a]
                assert all(fmpz(p).is_prime() for p in factors)
            else:
                factors = complete_factors(n, order)
                if factors is None:
                    partial += 1
                    continue
            composite += len(factors) > 1
            repeated += len(factors) != len(set(factors))
        else:
            if not small_prime_proof(n, base):
                continue
            factors = (n,)
        cases[d] = symbols(base, order, factors)

    reference = next(d for d in cases if d % 2)
    inverse = pow(reference**2, -1, modulus)
    constants = tuple(c * inverse % order for c in cases[reference])
    assert all(order // gcd(order, c) == modulus for c in constants[::2])
    assert all(c == 0 for c in constants[1::2])
    errors = 0
    for d, row in cases.items():
        assert row == tuple(c * d*d % order for c in constants)
        errors += sum(x != c for x, c in zip(row, constants, strict=True))
    count = (len(cases) - 1) * len(constants)
    print("a, reference D, resolved primes and composites, repeated, partial, prime-scan negatives",
          a, reference, len(cases) - composite, composite, repeated, partial,
          limit - len(cases) - partial)
    print("Predictions, signatures, vector order, failures using a constant",
          count, len(set(cases.values())), order // gcd(order, *constants), errors)
    return errors


def multiplicity_control():
    constants = symbols(8, 32, REFERENCE_FACTORS[5])
    for d in range(1, 97**2 + 1):
        base = 8*d
        if pow(base, 16, 97**2) != 97**2 - 1:
            continue
        factors = complete_factors(base**16 + 1, 32)
        if factors is None:
            continue
        assert factors.count(97) >= 2
        assert symbols(base, 32, factors) == tuple(c*d*d % 32 for c in constants)
        changes = sum(value != 0 for value in local_codes(base, 32, 97))
        print("Repeated control D, factors, changes dropping one copy", d, factors, changes)
        return
    print("No complete repeated control")


def oracle_controls():
    # Fixed class counts and uniform hidden locations. Try every test allocation.
    sizes = (1, 2, 3)
    options = [range(n + 1) for n in sizes]
    checked = 0
    for counts in product(*options):
        for quota in range(1, 4):
            cap = sum(Fraction(min(quota, n)*h, n)
                      for n, h in zip(sizes, counts, strict=True))
            for allocation in product(*options):
                if sum(allocation) != quota:
                    continue
                miss = prod(Fraction(comb(n-h, k), comb(n, k))
                            for n, h, k in zip(sizes, counts, allocation, strict=True))
                assert 1 - miss <= cap
                checked += 1
    # One class, six locations and a single test. Only the location oracle sees the label.
    fixed_hits = [0] * 6
    oracle_hits = 0
    for positive in range(6):
        labels = [i == positive for i in range(6)]
        for i, label in enumerate(labels):
            fixed_hits[i] += label
        oracle_hits += labels[labels.index(True)]
    assert fixed_hits == [1] * 6 and oracle_hits == 6
    print("Conditional allocation checks", checked)


def bounds():
    modulus = 1 << (24 + 2 - 2*8)
    cells = len({d*d % modulus for d in range(modulus)})
    assert cells == 128 + 32 + 8 + 2 + 1 + 1
    rate = Fraction("1.781072417990198") * 79 / 332_192_807
    year = 31_557_600
    steps = 332_192_650
    plain = (8 << 23) - 1
    short = steps * Fraction("0.005348248477")
    protected = ((steps - plain) * Fraction("0.0053903609822")
                 + plain * Fraction("0.0055549011641"))
    boundaries = 318 * (683 * Fraction("0.019006243") + 684 * Fraction("0.004154600"))
    required = (rate * cells * 2) ** -1
    threshold = -(-required.numerator // required.denominator)
    assert (threshold - 1)*rate*cells < Fraction(1, 2) <= threshold*rate*cells
    print("Cells, necessary jobs for gross half", cells, threshold)
    for label, charge in (("short", short), ("protected", protected + boundaries)):
        slots = year // charge
        print(label, "days per job, annual slots, years for required jobs",
              float(charge/86400), slots, float(threshold*charge/year))
    for k in (16, 17):
        print("Quota, fixed and oracle union ceilings", k, float(k*rate), float(k*rate*cells))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert sum(check_panel(a) for a in range(5, 9)) > 0
    multiplicity_control()
    oracle_controls()
    bounds()
