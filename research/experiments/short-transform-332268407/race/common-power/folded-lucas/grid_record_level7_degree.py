"""Check attempted degree reductions in the two signed level-seven rows."""
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_record_level7 import reader
from proth_eta_onepole import class_number

D = 332_192_839
R = 166_096_393
H = D//2


def zero_hit(degree, p, quotient, z_mod_p2):
    """A first-power divisor incompatible with a prime times a square."""
    assert fmpz(p).is_prime() and 0 < quotient < p
    m = p*p
    assert (pow(2, degree+2, m) - z_mod_p2**2) % m == p*quotient
    if p % 24 == 7:
        h = class_number(p)
        assert h == {47: 5, 10_903: 41}[p] and gcd(h, degree) == 1
        assert p > 8  # A generator of norm 2 cannot exist.


def strip():
    read = reader()
    assert D % 48 == 7 and read(D) == read(55)
    assert read(55) == ([0, 0, 1, 0, 0, 0, 1, 1], [0, 0, 1, 0, 1, 1, 1, 0])
    assert read(79) == ([0, 0, 1, 1, 0, 0, 1, 0], [1, 1, 1, 1, 0, 0, 1, 1])
    assert D-96 < 2*R-1 <= D-48
    degree = D-48
    bound = isqrt(1 << (degree+2-2*R))
    assert bound == 11
    rows = [(j, (1+pow(2, R, 7)*j) % 7) for j in range(-bound, bound+1)
            if (1+pow(2, R, 3)*j) % 3]
    q = pow(2, degree, 7)
    rows = [(j, r) for j, r in rows if r in ((q+1) % 7, -(q+1) % 7)]
    assert rows == [(-9, 4), (-6, 3), (5, 4), (8, 3)]
    divisors = {-9: (47, 29), -6: (17, 6), 5: (17, 6), 8: (41, 20)}
    for j, _ in rows:
        p, quotient = divisors[j]
        zero_hit(degree, p, quotient, 1+pow(2, R, p*p)*j)
    print("Only possible lower period representative", degree, rows)


def lift(seed):
    """Trace of beta^(D/11) by exact integer doubling with norm 2^11."""
    p = 4*(1 << 11) - seed*seed
    assert D % 11 == 0 and p > 8 and fmpz(p).is_prime() and gcd(D, p) == 1
    index = D//11
    u, v = fmpz(2), fmpz(seed)
    n = 0
    for bit in bin(index)[2:-1]:
        adjacent = u*v - (fmpz(seed) << (11*n))
        if bit == "0":
            u, v = u*u - (fmpz(2) << (11*n)), adjacent
        else:
            u, v = adjacent, v*v - (fmpz(2) << (11*(n+1)))
        n = 2*n + int(bit)
    assert 2*n+1 == index
    return u*v - (fmpz(seed) << (11*n))


def smaller_degrees(x):
    """Eliminate every d < H for the trace coordinate and the unit root."""
    modulus = 1 << 100
    low = int(x % modulus)
    inverse = pow(low, -1, modulus)
    for d in range(1, 100):
        for residue in (low, (low + (inverse << d)) % modulus):
            assert min(residue, modulus-residue)**2 >= 4 << d

    transitions = abs(x) ^ (abs(x) >> 1)
    positions = []
    d = 100
    while d < H:
        bits = transitions & ((fmpz(1) << (d-1))-1)
        i = bits.bit_length()-1
        assert i+2 <= d <= 2*i-2
        positions.append(i)
        d = 2*i-1
    print("Trace mod 2^100, transition count, last index", low, len(positions), positions[-1])


def isolated(seed, row, residue3, scaled_floor):
    x = lift(seed)
    assert x % 4 == 1 and x % 7 == row and x % 3 == residue3
    # floor(100*x/2^H) by exact signed division.
    assert (100*x >> H) == scaled_floor
    print("Seed, trace bits, row, floor(100*x/2^H)", seed, x.bit_length(), row, scaled_floor)
    smaller_degrees(x)

    # Any overlap at d >= H has trace x + j*2^H with |j| <= 5.
    # For odd d <= D-6, the Hasse radius is at most sqrt(2)/4 in these units.
    # Use the exact bounds to check all d through D-10 individually, then
    # exclude all earlier degrees by size.
    matches = []
    for j in range(-5, 6):
        y = x + (fmpz(j) << H)
        if y % 3 == 0:
            continue
        a = abs(y)*1000 >> H
        assert a > 100  # earlier radii are below 0.1
        for gap in (0, 2, 4, 6, 8, 10):
            degree = D-gap
            if degree % 3 == 0 or (a*a << gap) >= 8_000_000:
                continue
            q = pow(2, degree, 7)
            if y % 7 in ((q+1) % 7, -(q+1) % 7):
                matches.append((gap, j))
    if seed == -79:
        assert matches == [(0, 0), (2, 2)]
        p = 10_903
        zero_hit(D-2, p, 3191, int(x % (p*p)) + 2*pow(2, H, p*p))
    else:
        assert matches == [(0, 0)]
    print("Possible overlaps (degree gap, trace shift)", matches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for independent verification")
    ctx.threads = 1
    start = process_time()
    assert D == 2*H+1 and D % 6 == 1 and H % 6 == 3
    strip()
    isolated(-79, 3, 1, -157)
    isolated(37, 4, 2, -275)
    print("CPU seconds", round(process_time()-start, 3))
