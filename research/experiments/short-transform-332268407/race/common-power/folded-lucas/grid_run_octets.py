"""Check every transfer octet at small squares and both ends at the actual cutoff."""

from math import gcd, isqrt

from flint import ctx, fmpz, nmod_poly

from grid_run_inverse import transfer
from proth_binary_interval import LIMIT
from proth_eta import pentagonal
from proth_eta_chain import primes


def theta(size):
    coeffs = [0]*size
    for s in range(1, isqrt(size-1)+1):
        if s % 3:
            coeffs[s*s] = 1
    return nmod_poly(coeffs, 2)


def hecke_columns():
    """Compute T5 and T7 on the seven basis elements through the Sturm bound."""
    w = theta(50)
    basis = [w.pow_trunc(i, 50) for i in range(1, 8)]
    zero = nmod_poly([], 2)
    for p, expected in [(5, {5: w+w**4, 7: w**2+w**5}), (7, {7: w+w**4})]:
        for i, form in enumerate(basis, 1):
            image = expected.get(i, zero)
            for n in range(1, 8):
                bit = form[n*p]
                if n % p == 0:
                    bit += form[n//p]
                assert bit == image[n]
    print("Sturm checks for T5 and T7", 2*7*7)


def direct_taps(squares):
    """Share powers of W across all square indices, storing series as bitsets."""
    top = max(squares)
    mask = (1 << (top+1))-1
    shifts = [i*i for i in range(1, isqrt(top)+1) if i % 3]
    value = sum(1 << s for s in shifts)
    taps = {h: [] for h in squares}
    for k in range(1, top+1, 3):
        previous = value
        # Multiply by W³ as W times W(q²).
        for step in (1, 2):
            product = 0
            for s in shifts:
                product ^= value << (step*s)
            value = product & mask
        difference = previous ^ value
        for h in squares:
            if (difference >> h) & 1:
                taps[h].append(k)
    return taps


def small_squares():
    """Compare the literal tap positions with the compressed Euler-product formula."""
    total = active = 0
    squares = [r*r for r in range(1, 100) if gcd(r, 6) == 1]
    for h, observed in direct_taps(squares).items():
        if h <= 169:
            assert observed == transfer(h)
        size = (h-1)//24 + 1
        euler = nmod_poly(pentagonal(1, size), 2)
        numerator = nmod_poly(pentagonal(3, size), 2).pow_trunc(9, size)
        denominator = euler.pow_trunc(3, size)
        ratio = numerator.mul_low(denominator.inverse_series_trunc(size), size)
        ratio = ratio.left_shift(1).truncate(size)
        row = euler
        predicted = [1]
        assert row[size-1] == 1
        for j in range(1, size):
            row = row.mul_low(ratio, size)
            total += 1
            if row[size-1]:
                active += 1
                predicted.extend(range(24*j-20, 24*j+2, 3))
        assert predicted == observed
    assert (total, active) == (4488, 1978)
    print("Octets and active octets", total, active)


def first_octet():
    size = 500**2 + 1
    seventh = theta(size).pow_trunc(7, size)
    checked = 0
    for root in range(1, 501):
        if gcd(root, 6) != 1:
            continue
        predicted = sum(e*(e+1)//2 for p, e in fmpz(root).factor() if p % 12 == 5)
        assert seventh[root*root] == predicted % 2
        checked += 1
    print("Hecke predictions checked at squares", checked)


def actual_cutoff():
    """Sieve 12i+5 once, then count prefixes ending at each odd integer root."""
    flags = bytearray([1])*((LIMIT+7)//12)
    for p in primes(isqrt(LIMIT)):
        if p <= 3:
            continue
        start = (p*p-5+11)//12
        start += (-5*pow(12, -1, p)-start) % p
        flags[start::p] = bytes(len(range(start, len(flags), p)))

    counts = []
    power = 1
    while 5**power <= LIMIT:
        bound = int(fmpz(LIMIT).root(power))
        assert bound**power <= LIMIT < (bound+1)**power
        count = flags.count(1, 0, (bound+7)//12)
        counts.append(count)
        print("Odd power, cutoff, primes 5 mod 12", power, bound, count)
        power += 2
    assert counts == [754986, 19, 3, 1, 1, 1]
    assert sum(counts) % 2 == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    hecke_columns()
    first_octet()
    small_squares()
    actual_cutoff()
