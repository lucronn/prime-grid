"""Bounds on coefficientwise Fourier masks for the 62-row Eisenstein detector."""
from fractions import Fraction
from math import comb, gcd, prod

from flint import ctx, fmpz, nmod_mat

from grid_radial_common_density import N
from grid_radial_eisenstein import character, local, witness_field
from grid_radial_walk import saved_step
from grid_strip_holdout import small_primes


def bounds():
    r = witness_field()
    q = saved_step()
    assert q.bit_length() == 110_852_886 and q % r == 0
    primorial_bits = fmpz.primorial_ui(262144).bit_length()
    assert primorial_bits == 377_193
    total = q.bit_length()+primorial_bits
    large_primes = [p for p in small_primes(300000) if p > 262144]
    assert len(large_primes) >= 487 and large_primes[486] < 2**19
    p = large_primes[0]
    assert p == 262147 and p-1 == 2*3*43691 and fmpz(43691).is_prime()
    assert all(pow(r, (p-1)//d, p) != 1 for d in (2, 3, 43691))

    # Conditioning on the small primes improves both harmonic sums.
    small = list(small_primes(65536))[1:]
    wheel = prod(small)
    ratio = Fraction(prod(p-1 for p in small), wheel)
    assert wheel.bit_length() <= 94_026 and ratio < Fraction(11, 100)
    half = (N+44)//2
    harmonic = 1+Fraction(7*94_026, 10)+Fraction(11, 100)*(1+Fraction(7*half, 10))
    density = (2*harmonic+2**19+1)/(r-1)
    assert density*2**487 < Fraction(951, 1000)

    # One endpoint contribution per possible d plus at most 9,975,704 targets.
    base_bits = N-total-19
    required = half+516
    assert 9_975_704 < 2**24 and half > 24
    capacity = (base_bits-required)//512
    assert capacity == 107159
    assert required-487 >= 512 and half+1-required < -512
    assert density*2**487+Fraction(1, 2**512) < 1
    phi = [sum(gcd(i, j) == 1 for i in range(1, j+1)) for j in range(1, 594)]
    assert sum(phi[:592]) == 106630 and sum(phi[:592])+529 == capacity
    assert sum(phi) > capacity
    print("Primes, last, unrefined length bits, minimum refined length bits",
          487, large_primes[486], base_bits, base_bits-512*capacity)
    print("Wheel fraction and scaled exceptional bound", float(ratio), float(density*2**487))
    print("Extension and Hasse total", capacity)


def field_controls():
    """Test every Fourier support in F7*, using orders beyond the characteristic."""
    r = 7
    roots = list(range(1, r))
    for width in (1, 3, 9):
        degree = len(roots)*width
        points = [a+p*j for p, a in ((2, 1), (3, 2)) for j in range(degree)]
        rows = [[comb(t, k)*pow(root, t, r) % r
                 for root in roots for k in range(width)] for t in points]
        dimensions = []
        for mask in range(1, 1 << len(roots)):
            chosen = [j for j in range(degree) if mask >> (j//width) & 1]
            matrix = nmod_mat([[row[j] for j in chosen] for row in rows], r)
            nullity = len(chosen)-matrix.rank()
            if nullity:
                dimensions.append((mask.bit_count(), nullity))
        assert min(dimensions) == (4, width)
        assert dimensions.count((4, width)) == 3
        assert max(dimensions) == (6, 2*width)
        print("Hasse width, minimum support and full nullity",
              width, min(dimensions)[0], max(dimensions)[1])

    for k in range(54):
        values = [comb(5+21*t, k) % r for t in range(20)]
        for _ in range(k//r):
            values = [(b-a) % r for a, b in zip(values, values[1:])]
        assert len(set(values)) == 1
        if k % r == 0:
            assert values[0] != 0
    print("Hasse restriction checks", 54)


def sieve_controls():
    """Use a small field admitting all three exact prime-order frequencies."""
    r, ell, c = 211, 13, 423
    period = 2*r*ell
    table = character(ell)
    assert c % r == 1 and table[c % ell] == -1 and gcd(c, period) == 1
    terms = [local(c+period*t, table, r) for t in range(4096)]
    coefficients = {1: 1}
    for p in (3, 5, 7):
        first = -c*pow(period, -1, p) % p
        assert (c+first*period) % p == 0 and c > p
        run = longest = 0
        classes = set()
        for t in range(first, len(terms), p):
            run = run+1 if terms[t] else 0
            longest = max(longest, run)
            if terms[t]:
                classes.add(t % 11)
        assert longest >= 8 and len(classes) == 11
        print("Divisor, longest nonzero run, represented classes mod 11", p, longest, len(classes))
        root = next(w for w in range(2, r) if pow(w, p, r) == 1)
        for w, b in list(coefficients.items()):
            shifted = w*root % r
            assert shifted not in coefficients
            coefficients[shifted] = -b*pow(root, -first, r) % r
    assert len(coefficients) == 8
    for t in range(len(terms)):
        value = sum(b*pow(w, t, r) for w, b in coefficients.items()) % r
        assert bool(value) == (gcd(c+period*t, 3*5*7) == 1)
    print("Product mask frequencies and points", len(coefficients), len(terms))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    field_controls()
    sieve_controls()
