"""Scaled controls for symbolic descriptions of the A=5r² doubling path."""

from math import factorial

from flint import ctx, fmpz

from grid_fold_curve import parameters, trajectory


def orbit(depth, generators):
    """Enumerate units modulo (2, sqrt(-10))^(2*depth+1), up to sign."""
    real_modulus = 1 << (depth+1)
    imag_modulus = 1 << depth
    seen = {(1, 0)}
    pending = list(seen)
    while pending:
        x, y = pending.pop()
        for a, b in generators:
            r, i = a*x-10*b*y, a*y+b*x
            value = min((r % real_modulus, i % imag_modulus),
                        (-r % real_modulus, -i % imag_modulus))
            if value not in seen:
                seen.add(value)
                pending.append(value)
    return seen


def frobenius():
    for w in (4, -4):
        assert (w*w-5) % 11 == 0 and (-10-1) % 11 == 0
        order = 1 + sum((y*y - x*(x*x + 12*x + 18-8*w)) % 11 == 0
                        for x in range(11) for y in range(11))
        assert abs(12-order) == 2
        print("w, trace over F11", w, 12-order)
    counts = []
    for depth in range(1, 9):
        subgroup = orbit(depth, [(-11, 0), (9, -2)])
        full = orbit(depth, [(1, 1), (1, -1)])
        assert subgroup < full
        assert 2*len(subgroup) == len(full) == 2**(2*depth-1)
        counts.append(len(full))
    print("Preimage orbit sizes over K", counts)


def scaled_endpoints():
    p = 1+10*8**2
    assert fmpz(p).is_prime()
    root = int(fmpz(5).sqrtmod(p))
    counts = [[0, 0] for _ in range(4)]
    for base in range(1, p):
        for j, ((x, y), (z, t), _) in enumerate(trajectory(p, base, 1, 0, 4)):
            for i, w in enumerate((root, -root)):
                assert (x+w*y) % p or (z+w*t) % p
                counts[j][i] += (x+w*y) % p == 0
    assert counts == [[0, 0], [2, 2], [8, 8], [32, 32]]
    print("Preimages at p=641, both orientations", counts[1:])


def scaled_neighbors():
    common = 2**101 * 5005**2
    labels = [(5*r*r, t) for r in (1, 7, 11, 13, 77, 91, 143, 1001)
              for t in range(32)]
    values = [(a, t, 1+(common << (2*t))//a) for a, t in labels]
    checks = primes = 0
    for a, t, p in values:
        if not fmpz(p).is_prime():
            continue
        primes += 1
        for b, u, n in values:
            if (a, t) == (b, u):
                continue
            denominator = b << (2*max(0, t-u))
            numerator = denominator - (a << (2*max(0, u-t)))
            assert max(abs(numerator), denominator) < 2**89
            assert (denominator*n-numerator) % p == 0
            checks += 1
    assert primes == 9 and checks == primes*(len(values)-1)
    print("Scaled primes and other-label congruences", primes, checks)


def bounds(degree):
    bits = 512
    h = bits + degree.bit_length() + 2
    resultant_bits = 10*degree*h + 24*degree**2
    assert resultant_bits < 332_192_815
    assert factorial(7)*2**77 < 2**90
    assert 3**42 > 2**63
    c = (2*degree-1).bit_length()+20
    steps = 4*degree+2*c+5
    assert 2**(2*steps-8*degree-4*c) > h+4
    depth = 1
    while 2**(2*depth-1) <= degree:
        depth += 1
    print("D, h, resultant bits, terminal depth, maximum described states",
          degree, h, resultant_bits, depth, steps)
    for s in (47_742_164, 93_482_100):
        print("Depth, log2 degree, minimum states outside bounds",
              s, 2*s-1, (s+1)//(steps+1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    ctx.threads = 1
    parameters()
    frobenius()
    scaled_endpoints()
    scaled_neighbors()
    bounds(3500)
    bounds(1)
