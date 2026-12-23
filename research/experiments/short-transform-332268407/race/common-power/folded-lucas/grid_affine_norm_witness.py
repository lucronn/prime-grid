"""Predict the base-seven checkpoint by two reciprocity calculations."""
from math import gcd
from random import Random

from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import powmod

from grid_affine_norm_chain import N, ROWS, parameters


SURVIVORS = {
    # D: (draw index, u check, expected target exponent, saved binary squares)
    256: (3, 694_997_396, 77, 8),
    1024: (1, 523_728_795, 1357, 11),
    2048: (12, 924_392_068, 1899, 11),
}


def dyadic_target(degree):
    """Compute the D-th residue symbol in the full cyclotomic quotient over F_7."""
    order = 3*degree
    t = degree//2
    z = nmod_poly([0, 1], 7)
    phi = z**degree-z**t+1
    orbit_size = degree//8
    assert pow(7, orbit_size, order) == 1 and pow(7, orbit_size//2, order) != 1
    quotient = (7**orbit_size-1)//degree
    assert quotient*degree == 7**orbit_size-1
    # Two traversals choose different representatives in every Frobenius orbit.
    products = []
    for sequence in (range(1, order), range(order-1, 0, -1)):
        covered = set()
        combined = nmod_poly([1], 7)
        for k in sequence:
            if k in covered or gcd(k, order) != 1:
                continue
            orbit = {k*pow(7, j, order) % order for j in range(orbit_size)}
            assert len(orbit) == orbit_size and covered.isdisjoint(orbit)
            covered.update(orbit)
            local = 1-2*pow(z, order-k, phi)
            combined = combined*pow(local, pow(k, -1, degree), phi) % phi
        assert len(covered) == degree
        products.append(pow(combined, quotient, phi))
    symbol = products[0]
    assert symbol == products[1]
    # In the basis 1,y with y=z^t the six rotations are fixed signed pairs.
    rotations = [(1, 0), (0, 1), (6, 1), (6, 0), (0, 6), (1, 6)]
    r = symbol.degree() % t
    rotation = rotations.index((int(symbol[r]), int(symbol[r+t])))
    exponent = rotation*t+r
    assert exponent % 3 == 0 and exponent % 2 == 1
    assert pow(z, exponent, phi) == symbol
    return exponent//3


def target(degree, a_mod_21, dyadic):
    """Join the dyadic target to the cubic symbol in the Eisenstein integers."""
    assert a_mod_21 % 7 == 2
    y = pow(a_mod_21, degree//2, 7)

    def primary(omega):
        unit = 1 if a_mod_21 % 3 == 0 else -omega
        return unit*(1+y*omega)

    cubic_value = (primary(2)**2*primary(4)**4) % 7
    cubic = {1: 0, 2: 1, 4: 2}[cubic_value]
    exponent = dyadic+degree*((cubic-dyadic)*pow(degree, -1, 3) % 3)
    assert exponent % degree == dyadic and exponent % 3 == cubic
    return cubic, exponent


def sparse_target(a, t, exponent):
    """Use only powers below t and y, with signed rotations modulo y²-y+1."""
    rotation, r = divmod(exponent, t)
    y = a**t
    return a**r*(1, y, y-1, -1, -y, 1-y)[rotation]


def saved_draw(degree, left, right):
    attempts, check, expected, saved = SURVIVORS[degree]
    shift, free, residue, first, end = parameters(degree, left, right)
    rng = Random(2310)
    for _ in range(attempts):
        u = 14*rng.randrange(first, end)+residue
    assert u % 1_000_000_007 == check
    j = degree.bit_length()-1
    assert shift > 2*j and pow(2, shift, 7)*u % 7 == 2
    a_mod_21 = pow(2, shift, 21)*u % 21
    dyadic = dyadic_target(degree)
    cubic, exponent = target(degree, a_mod_21, dyadic)
    assert exponent == expected

    # Bound (n-1)/2^N from 81 leading bits, without expanding n.
    head = u >> (free-80)
    two = arb(2)
    scale = two**(-(N % degree))
    lower = (arb(head)/two**80)**degree*scale-two**-100
    upper = (arb(head+1)/two**80)**degree*scale
    assert arb("1.5") < lower < upper < 3
    assert lower > 2 or upper < 2
    euler_bits = N+int(lower > 2)
    checkpoint_bits = N-j
    assert euler_bits-checkpoint_bits == saved
    coefficient_bits = (N//degree-1)//2-j
    assert degree*(1+2*(coefficient_bits+j)) <= N
    assert free+1 < coefficient_bits
    print("Order, a mod 21, dyadic, cubic, target, Euler bits, checkpoint bits,",
          "saved, coefficient bits")
    print(3*degree, a_mod_21, dyadic, cubic, exponent, euler_bits, checkpoint_bits,
          saved, coefficient_bits)
    print("Normalized exponent interval", lower.str(17), upper.str(17))


def reduced(degree):
    t = degree//2
    shift = 24
    assert shift > 2*(degree.bit_length()-1)
    labels = primes = 0
    dyadic = dyadic_target(degree)
    for u in range(1, 1800, 2):
        a = u << shift
        if a % 7 != 2:
            continue
        labels += 1
        y = a**t
        n = y*y-y+1
        assert (u**t)**2+u**t < 1 << (shift*t)
        cubic, exponent = target(degree, a % 21, dyadic)
        expected = sparse_target(a, t, exponent) % n
        assert expected == pow(a, exponent, n)
        checkpoint = powmod(7, (n-1)//(3*degree), n) == expected
        euler = powmod(7, (n-1)//2, n) == n-1
        assert checkpoint == euler == bool(fmpz(n).is_probable_prime())
        if euler:
            primes += 1
            assert powmod(7, (n-1)//degree, n) == pow(a, 3*dyadic, n)
            assert powmod(7, (n-1)//3, n) == pow(a, degree*cubic, n)
    print("Reduced order, labels, Euler certificates", 3*degree, labels, primes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    for degree, left, right, _ in ROWS:
        if degree in SURVIVORS:
            saved_draw(degree, left, right)
    for degree in (16, 32, 64):
        reduced(degree)
