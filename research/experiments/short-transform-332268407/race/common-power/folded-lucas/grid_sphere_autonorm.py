"""Build a prime by norms in Q(zeta_12), and bound variable-conductor extensions."""
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from construction_variable import prime_table, small_product
from grid_companion_powers import viewer_sieve
from grid_record_level7_predict import LAST, WIDTH, pixels
from principal_norm import PRIMES

PHI = fmpz_poly.cyclotomic(12)
X = fmpz_poly([0, 1])
L = 12*31*37
LOW = 110_000_000


def tree(values):
    while len(values) > 1:
        row = [values[i]*values[i+1] for i in range(0, len(values)-1, 2)]
        if len(values) % 2:
            row.append(values[-1])
        values = row
    return values[0]


def draws(p, length):
    """The list uses no information about a target residue or prime."""
    rng = Random(972972+p)
    for _ in range(length):
        word = rng.getrandbits(40)
        v = [((word >> (5*j)) & 31)-16 for j in range(8)]
        yield fmpz_poly(v[:4]), fmpz_poly(v[4:])


def power(a, p):
    """Short chains in the same quartic field."""
    a2 = (a*a) % PHI
    a4 = (a2*a2) % PHI
    a8 = (a4*a4) % PHI
    a16 = (a8*a8) % PHI
    if p == 31:
        return (a16*a8*a4*a2*a) % PHI
    assert p == 37
    return (a16*a16*a4*a) % PHI


def norm(a, b, p):
    if a == b:
        return fmpz(1)
    numerator = PHI.resultant(power(a, p)-power(b, p))
    divisor = PHI.resultant(a-b)
    assert numerator and numerator % divisor == 0
    return numerator//divisor


def direct(a, b, p):
    """Use the full conductor, independently of the two-stage norm."""
    polynomial = a(X**p)-b(X**p)*X**12
    return fmpz_poly.cyclotomic(12*p).resultant(polynomial)


def common(length):
    values = {p: [norm(a, b, p) for a, b in draws(p, length)] for p in (31, 37)}
    left, right = (tree(row) for row in values.values())
    joint = left.gcd(right)
    small = fmpz.primorial_ui(4096)*tree([fmpz(1+L*i) for i in range(1, LOW//L+1)])
    bad = joint.gcd(small)
    while True:
        larger = joint.gcd(bad*bad)
        if larger == bad:
            break
        bad = larger
    q = int(joint//bad)
    print("Product bits and raw gcd bits", left.bit_length(), right.bit_length(), joint.bit_length())
    print("Remaining gcd", q)
    assert q > LOW and q < L*L and gcd(q, L) == 1
    selected = {}
    for p, row in values.items():
        hits = [i for i, value in enumerate(row) if value.gcd(q) > 1]
        assert len(hits) == 1
        idx = hits[0]
        a, b = next(pair for j, pair in enumerate(draws(p, length)) if j == idx)
        assert direct(a, b, p) == row[idx] and row[idx] % (q*q)
        selected[p] = a, b, row[idx]
        print("Index, order, norm bits and coefficients", idx, p, row[idx].bit_length(),
              [int(a[i]) for i in range(4)], [int(b[i]) for i in range(4)])
    assert selected[31][2].gcd(selected[37][2]) == q
    return q, selected


def recover(q, selected):
    """Recover all roots from resultants before invoking any primality oracle."""
    for p, (a, b, value) in selected.items():
        f = sum((a**k*b**(p-1-k)) % PHI for k in range(p)) % PHI
        assert PHI.resultant(f) == value

        def derivative(direction):
            # Twelve times the derivative at zero for a polynomial of degree <= 4.
            weights = (-25, 48, -36, 16, -3)
            return sum(weight*int(PHI.resultant(f+i*direction))
                       for i, weight in enumerate(weights))

        u = derivative(X)*pow(derivative(X**0), -1, q) % q
        z = int(a(u))*pow(int(b(u)), -1, q) % q
        assert PHI(u) % q == f(u) % q == 0
        assert pow(u, 12, q) == 1 and pow(z, p, q) == 1
        assert gcd((pow(u, 6, q)-1)*(pow(u, 4, q)-1)*(z-1), q) == 1
        conjugates = [pow(u, j, q) for j in (1, 5, 7, 11)]
        assert len({int(a(v))*pow(int(b(v)), -1, q) % q for v in conjugates}) == 4
        print("Order-12 root, other order and its root", u, p, z)
    assert (12*37)**3 < q < L**2
    assert fmpz(q).is_prime()


def diagonals(q):
    """Check the excluded offsets through the actual unwrapped viewer lines."""
    y, x = divmod(LAST-q, WIDTH)
    print("Upper and reflected positions", (x, y), (WIDTH-1-x, WIDTH-1-y))
    nearby = pixels([q, q-32766, q+32766, q-32768, q+32768])
    assert {v for v, hit in nearby.items() if hit} == {q, q-32766}
    for jump in (WIDTH-1, WIDTH+1):
        # Moving to larger labels moves up one row, horizontally right or left.
        left, right = (x, WIDTH-1-x) if jump < WIDTH else (WIDTH-1-x, x)
        back = min(left, (WIDTH-1)//2-y, (q-1)//jump)
        ahead = min(right, y)
        offsets = range(-back, ahead+1)
        flags = viewer_sieve(LAST, f"""
          const hits=primeProgression({q+jump*ahead},{len(offsets)},{jump});
          process.stdout.write(hits.reverse());
        """)
        forbidden = {p: -pow(jump, -1, p) % p for p in (3, 31, 37) if jump % p}
        removed = 0
        for j, hit in zip(offsets, flags, strict=True):
            n = q+j*jump
            blocked = any(j % p == residue for p, residue in forbidden.items())
            assert n > 37 and blocked == (gcd(n, L) > 1)
            assert hit == fmpz(n).is_prime()
            assert not (blocked and hit)
            removed += blocked
        print("Stride, excluded classes, length, blocked, primes",
              jump, forbidden, len(flags), removed, sum(flags))


def support(t):
    """Number of prime ideals of norm below 8192 in Q(zeta_t)."""
    count = 0
    for prime in range(2, 8192):
        if not fmpz(prime).is_prime():
            continue
        away = t
        while away % prime == 0:
            away //= prime
        power = prime
        degree = 1
        while power < 8192 and (power-1) % away:
            power *= prime
            degree += 1
        if power < 8192:
            count += int(fmpz(away).euler_phi())//degree
        if prime < 50:
            # Count distinct geometric roots fixed by each small Frobenius power.
            ring = fmpz_mod_poly_ctx(prime)
            x = ring([0, 1])
            phi = ring(fmpz_poly.cyclotomic(t).coeffs())
            for j in range(1, 5):
                fixed = (pow(x, prime**j, phi)-x).gcd(phi).degree()
                expected = int(fmpz(away).euler_phi()) if (prime**j-1) % away == 0 else 0
                assert fixed == expected
    return count


def field_bound():
    golden = (1+arb(5).sqrt())/2
    assert golden**38 > 2**26 and golden**2 > 2
    # Euler's totient is even above conductor two, so d<38 gives d<=36.
    # t <= 2*phi(t)^2. Remove t=2 mod 4, which repeats an odd conductor.
    fields = {}
    for t in range(1, 2*36**2+1):
        d = int(fmpz(t).euler_phi())
        if d <= 36 and t % 4 != 2:
            fields[t] = d+support(t)
    total = sum(fields.values())
    maximum = max(fields.values())
    assert (len(fields), total, maximum) == (48, 49_989, 1141)
    assert 2*maximum < 1 << 12 and 104*(1 << 36)+1 < 1 << 43
    assert 43 < 2*24
    primes = 2*total-len(fields)
    print("Fields, total coordinates, maximum per field, large-prime limit",
          len(fields), total, maximum, primes)
    return primes


def limits(primes):
    for bits, split, small, cost, target in (
        (332_200_000, 25_560_000, 52_000, 32, 8),
        (664_384_000, 51_110_000, 74_000, 33, 4),
    ):
        threshold = 99_999_999*arb(10).log()/arb(2).log()
        assert bits < 2*threshold
        assert 4*prod(p-1 for p in PRIMES if 5 <= p < 37) > 38*bits
        bound = max(48*(p+1)*bits//((p**48).bit_length()-49) for p in PRIMES[2:-1])
        assert small*(small-1) > bound and bound+1 < 1 << cost
        assert split > 1 << 24 and split**2 > bound
        assert bound//split <= 105 and 13*(split-3)-2*105 > bits
        lower = small_product(split)
        extra = prime_table(small)[0][small]
        total = lower+cost*(primes+extra)
        assert target*total < threshold
        print("Norm cap, totient cap, small-prime bits, powers and LCM bits",
              bits, bound, float(lower), extra, float(total))


def squared_lengths(poly):
    a, b, c, d = (int(poly[j]) for j in range(4))
    center = a*a+b*b+c*c+d*d+a*c+b*d
    delta = (a*b+b*c+c*d)*arb(3).sqrt()
    return center+delta, center-delta


def controls():
    n = 0
    for p in (31, 37):
        for a, b in draws(p, 32):
            assert power(a, p) == a**p % PHI
            assert power(b, p) == b**p % PHI
            value = norm(a, b, p)
            assert value == direct(a, b, p)
            lengths = zip(squared_lengths(a), squared_lengths(b))
            height = prod(max(v, w) for v, w in lengths)
            assert height > ((1+arb(5).sqrt())/2)**2
            assert 256*value > height**(p-3)
            n += 1
    print("Independent full-conductor checks", n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    q, selected = common(1 << 14)
    recover(q, selected)
    print("Search CPU seconds", round(process_time()-start, 3))
    diagonals(q)
    controls()
    limits(field_bound())
    print("CPU seconds excluding Node", round(process_time()-start, 3))
