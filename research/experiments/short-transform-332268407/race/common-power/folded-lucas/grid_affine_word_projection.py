"""Small exact controls for the two-gcd signal, its quotients and polynomial depth."""
from math import gcd, lcm, prod
from time import process_time

from flint import ctx, fmpz

from grid_affine_word_shifts import COUNT, FIELD, SIZE, STEP, bases, floor_bits


def valuation(n):
    return (n & -n).bit_length()-1


def signal(x, modulus, j, r):
    y = pow(x, 1 << j, modulus)
    return gcd(pow(y, 1 << r, modulus)-1, modulus)//gcd(y-1, modulus)


def small_quotients():
    """Search every additive period and every unit translation of a mixed ring."""
    powers = {3: 2, 5: 1, 17: 1}
    modulus = prod(p**e for p, e in powers.items())
    units = [x for x in range(modulus) if gcd(x, modulus) == 1]
    divisors = [d for d in range(1, modulus+1) if modulus % d == 0]
    cases = 0
    for r in (1, 2, 5):
        for j in range(5):
            active = {p: e for p, e in powers.items() if valuation(p-1) > j}
            full = [signal(x, modulus, j, r) for x in range(modulus)]
            for exact in (False, True):
                values = full if exact else [v > 1 for v in full]
                additive = next(d for d in divisors
                                if all(v == values[x % d] for x, v in enumerate(values)))
                kernel = [c for c in units if all(values[c*x % modulus] == values[x]
                                                   for x in units)]
                parts = {p: (p**(e-1) if exact else 1) for p, e in active.items()}
                assert additive == prod(p*k for p, k in parts.items())
                image = prod((p-1)*k//(1 << j) for p, k in parts.items())
                assert len(units) == image*len(kernel)
                cases += 1
                if r == 2:
                    print("Remaining j, exact, additive and unit image sizes",
                          j, exact, additive, image)
    print("Exhaustive quotient checks", cases)


def reduced_grid():
    # K0=8 and max u^D=49 < 2^7. Includes a repeated factor and shared primes.
    k0, kmax = 8, 12
    r = kmax-k0+1
    labels = {1+(u*u << k): (k, u*u) for k in (8, 10, 12) for u in (1, 5, 7)}
    primes = {p for p in labels if fmpz(p).is_prime()}
    modulus = lcm(*labels)
    active = {int(p) for p, _ in fmpz(modulus).factor() if valuation(int(p)-1) >= k0}
    assert active == primes == {257, 25_601, 50_177}
    odd = lcm(*(v for k, v in labels.values()))
    initial = pow(3, odd, modulus)
    assert signal(initial, modulus, k0-1, r) == prod(primes)
    for s in range(k0):
        state = pow(initial, 1 << s, modulus)
        assert signal(state, modulus, k0-1-s, r) == prod(primes)

    points = tests = 0
    for p in primes:
        k, odd_part = labels[p]
        for s in range(k0):
            size = 1 << (k-s)
            misses = 1 << (k0-1-s)
            cosets = size//misses
            root = pow(3, odd_part << s, p)
            assert pow(root, size//2, p) == p-1
            inv = pow(cosets, -1, p)
            observed = 0
            x = 1
            for _ in range(size):
                hit = signal(x, p, k0-1-s, r) > 1
                # Evaluate the indicator as a polynomial in x^misses.
                step = pow(x, misses, p)
                value = 0
                for _ in range(cosets):
                    value = (value*step+inv) % p
                assert hit == (step != 1)
                assert (1-value) % p == int(hit)
                observed += hit
                x = x*root % p
            assert x == 1 and observed == size-misses
            points += size
            tests += 1
    print("Reduced labels, prime product, tail stages, root evaluations",
          len(labels), prod(primes), tests, points)
    # The less restrictive bound u^D < 2^K0 alone can leave extra active factors.
    assert 49 < 64 and 1+(49 << 8) == 65*193 and valuation(193-1) == 6


def prize_parameters():
    rows = list(bases())
    odd = [b >> valuation(b) for b in rows]
    k0 = min(valuation(b) for b in rows)*SIZE+2*STEP
    kmax = max(valuation(b) for b in rows)*SIZE+COUNT*STEP
    assert kmax <= 2*k0 and floor_bits(max(odd)) < k0-1
    assert len(rows) == 81 and pow(2, 192, FIELD) == 1
    assert all((pow(b, SIZE, FIELD)*pow(2, 32*j, FIELD)+1) % FIELD
               for b in rows for j in range(6))
    # Check the decoder moduli independently of its residue tables.
    phases = 0
    for period, modulus in ((3, ((1 << 48)+1)*97*673), (37, (1 << 37)-1),
                            (47, (1 << 47)-1), (53, (1 << 53)-1)):
        assert pow(2, 32*period, modulus) == 1
        for b in rows:
            value = pow(b, SIZE, modulus)
            for j in range(period):
                assert gcd(1+value*pow(2, 32*j, modulus), modulus) == 1
                phases += 1
    for p in (2_212_009, (1 << 31)-1):
        assert fmpz(p).is_prime() and p % 128 != 1
    assert all(pow(b, SIZE, 65537) == 1 for b in rows)
    print("Decoder phases checked", phases)
    print("K0, Kmax, largest odd-part log floor, zero-test depth at 2^64 queries",
          k0, kmax, floor_bits(max(odd)), k0-1-64)
    # Log width from the row-overlap estimate in grid_affine_word_shifts.py.
    width = 36_150_052_284_582
    maximum = floor_bits(max(rows))+STEP*COUNT+1
    factors = (width+maximum-1)//maximum
    print("Largest label bits, minimum distinct primes, hit-bit width, 1% exact TB",
          maximum, factors, factors*23, width*98/(100*8*10**12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 128
    ctx.threads = 1
    start = process_time()
    small_quotients()
    reduced_grid()
    prize_parameters()
    print("CPU seconds", round(process_time()-start, 3))
