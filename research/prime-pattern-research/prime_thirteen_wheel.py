"""Check what an exact 13-prime line implies for possible Mersenne divisors."""

from fractions import Fraction
from math import comb, gcd, prod

from flint import fmpz

from prime_thirteen_directions import FIRST, STEP, prime
from structure import primes_through


OFFSETS = tuple(r*STEP for r in range(-6, 7))
LIMIT = max(abs(2*x-1) for x in OFFSETS)
MIN_P = 332_192_807
MAX_P = 536_838_145
START = 1 << 54


def local_ratio():
    """Enclose the product by directed rounding on a fixed-point grid."""
    unit = 10**20
    low = high = unit
    exceptional = set()
    moduli = primes_through(LIMIT)
    for ell in moduli[1:]:
        forbidden = {-v % ell for v in OFFSETS}
        blocked = (ell-1)//2 in forbidden
        assert len(forbidden) == (1 if ell <= 13 else 13)
        if blocked:
            exceptional.add(ell)
        allowed = ell-len(forbidden)
        # The baseline forbids p=0, and Q=0 removes one further residue.
        num = (allowed-int(not blocked))*(ell-1)
        den = allowed*(ell-2)
        if ell <= 13:
            assert num == den
        elif blocked:
            assert num*(ell-2) == den*(ell-1)
        else:
            assert den-num == 12
        if ell < 1000:
            starts = [p for p in range(1, ell) if all((p+x) % ell for x in OFFSETS)]
            passes = sum((2*p+1) % ell != 0 for p in starts)
            assert len(starts) == allowed and passes*(ell-1) == num
        low = low*num//den
        high = -(-high*num//den)
    independent = {int(p) for v in OFFSETS for p, _ in fmpz(abs(2*v-1)).factor()}
    assert independent == exceptional and len(exceptional) == 21
    assert all(fmpz(p).is_prime() for p in independent)
    # Sum 12/((j-13)(j-2)) for j>LIMIT is at most 12/(LIMIT-13).
    lower = Fraction(low, unit)*(1-Fraction(12, LIMIT-13))
    upper = Fraction(high, unit)
    assert Fraction(1125859, 10**6) < lower < upper < Fraction(1125898, 10**6)
    print("Count through bound, largest prime, collision primes",
          len(moduli), moduli[-1], sorted(exceptional))
    print("Relative local survival lower and upper", float(lower), float(upper))
    print("Outward rounded in units of 1e-6", lower*10**6//1, -(-upper*10**6//1))
    return sorted(exceptional)


def wheel_count(p, start, length, wheel):
    wheel_modulus = prod(wheel)
    trial_values = (2*k*p+1 for k in range(start, start+length))
    return sum(q % 8 in (1, 7) and gcd(q, wheel_modulus) == 1 for q in trial_values)


def by_residues(p, start, length, wheel):
    """Form each forbidden progression directly and cross off every hit."""
    keep = bytearray(int((k*p) % 4 in (0, 3)) for k in range(start, start+length))
    for ell in wheel:
        first = (-pow(2*p, -1, ell)-start) % ell
        for j in range(first, length, ell):
            keep[j] = 0
    return sum(keep)


def bound(wheel):
    # e_j is the jth elementary symmetric function of the reciprocals.
    elementary = [Fraction(1)]
    for ell in wheel:
        elementary.append(Fraction())
        for j in range(len(elementary)-1, 0, -1):
            elementary[j] += elementary[j-1]/ell
    choices = [(Fraction(2*(2**len(wheel)-1)), len(wheel))]
    constant = 0
    for j in range(1, len(wheel)):
        constant += 2*comb(len(wheel), j)
        choices.append((constant+START*elementary[j]/2, j))
    error, order = min(choices)
    assert order == 8 and error//1 == 828332
    print("Wheel pass fraction per period",
          float(prod(Fraction(ell-1, ell) for ell in wheel)/2))
    print("Doubling interval cut, integer error cap, fraction",
          order, error//1, float(error/START))
    assert 2*MAX_P*(START-1)+1 < 2**84
    assert MIN_P > max(wheel)


def check(wheel):
    original = FIRST+6*STEP
    other = 682_539_460_931
    for p in (original, other):
        assert all(prime(p+x) and p+x > LIMIT for x in OFFSETS)
        assert gcd(2*p+1, prod(wheel)) == 1
    assert other % 4 == 3 and prime(2*other+1) and pow(2, other, 2*other+1) == 1
    example = 352_362_611
    assert all(prime(example+70*x) for x in OFFSETS)
    assert prime(2*example+1) and pow(2, example, 2*example+1) == 1
    controls = [example, 334_424_399, 420_229_079, 465_673_739]
    controls.append(next(p for p in range(MIN_P+2, MIN_P+500, 4) if prime(p)))
    assert all(prime(p) and MIN_P <= p <= MAX_P for p in controls)
    assert {p % 4 for p in controls} == {1, 3}
    full = small = 0
    for p in controls:
        for n in (1, 2, 3):
            subset = wheel[:n]
            length = 4*prod(subset)
            expected = 2*prod(ell-1 for ell in subset)
            for start in (1, START+137):
                assert wheel_count(p, start, length, subset) == expected
                assert by_residues(p, start, length, subset) == expected
                small += 1
        for start in (1, 4096, START, START+135):
            length = 8192
            assert wheel_count(p, start, length, wheel) == by_residues(p, start, length, wheel)
            full += 1
    print("Complete periods and full-wheel intervals", small, full)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    wheel = local_ratio()
    check(wheel)
    bound(wheel)
