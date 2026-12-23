"""Test finite-pool selection by short cyclotomic norms, including class corrections."""
from collections import Counter
from itertools import combinations, product
from math import comb, exp, gcd, log1p
from random import Random
from time import process_time

from flint import fmpz, fmpz_mat, fmpz_poly

from proth_diffusion_filter import ELIGIBLE, PROOF, SETUP, YEAR
from proth_eta import EXPONENT
from proth_rough import GAMMA, harmonic_bounds


DEGREE = 32
MODULUS = fmpz_poly([1]+[0]*31+[1])
MULTIPLIERS = (1, 193)


def times(a, b):
    """Multiply coefficient vectors modulo X^d + 1."""
    d = len(a)
    assert len(b) == d
    out = [0]*d
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i+j < d:
                    out[i+j] += x*y
                else:
                    out[i+j-d] -= x*y
    return out


def cofactor(a):
    """Return F(A) together with the product of the other conjugates."""
    if len(a) == 1:
        return a[0], [1]
    conjugate = [x if i % 2 == 0 else -x for i, x in enumerate(a)]
    lower = times(a, conjugate)
    assert not any(lower[1::2])
    norm, rest = cofactor(lower[::2])
    return norm, times(conjugate, [v for x in rest for v in (x, 0)])


def extract(a, n):
    norm, b = cofactor(a)
    assert norm % n == 0 and times(a, b) == [norm]+[0]*(len(a)-1)
    if gcd(b[0], n) != 1:
        return None
    x = -b[-1]*pow(b[0], -1, n) % n
    assert pow(x, len(a), n) == n-1
    assert sum(v*pow(x, j, n) for j, v in enumerate(a)) % n == 0
    return x


def relative_class_number(conductor):
    order = conductor//4
    f = fmpz_poly([pow(5, j, conductor)-conductor//2 for j in range(order)])
    roots = fmpz_poly([-1]+[0]*(order-1)+[1])
    h, remainder = divmod(int(roots.resultant(f)), conductor**(order-1))
    assert remainder == 0
    return h


def check_class():
    assert relative_class_number(32) == 1 and relative_class_number(64) == 17
    # t = zeta + zeta^-1. P_j(t) = zeta^j + zeta^-j.
    t = fmpz_poly([0, 1])
    polys = [fmpz_poly([2]), t]
    for _ in range(2, 17):
        polys.append(t*polys[-1]-polys[-2])
    minimal = polys[16]
    assert minimal(-1) == -1
    beta = 3-polys[1]+polys[2]-polys[3]+polys[4]
    columns = []
    power = beta
    for _ in range(16):
        columns.append([int(power[k]) for k in range(16)])
        power = t*power % minimal
    characteristic = (-fmpz_mat(columns)).charpoly()
    assert all(c > 0 for c in characteristic.coeffs())
    assert characteristic[0] == 14081 and fmpz(14081).is_prime()
    # A bridge from the prime above 14081 to one above 193.
    bridge = [0]*32
    bridge[0] = bridge[9] = bridge[23] = 1
    bridge[2] = -1
    poly = fmpz_poly(bridge)
    assert MODULUS.resultant(poly) == 8*193*14081
    assert cofactor(bridge)[0] == 8*193*14081
    assert fmpz(193).is_prime()
    for q, z in ((14081, 4536), (193, 125)):
        assert pow(z, 32, q) == q-1 and poly(z) % q == 0
        assert extract(bridge, q) == z
    assert beta(4536+pow(4536, -1, 14081)) % 14081 == 0
    assert 3**(8*32)*193 < 2**(13*32)
    print("relative class numbers 1 and 17, real norm", characteristic[0],
          "bridge", MODULUS.resultant(poly))


def signed_vectors(d, weight):
    """Normalize two nonzero positions of opposite parity to 1 + X."""
    for positions in combinations(range(2, d), weight-2):
        for signs in product((-1, 1), repeat=weight-2):
            a = [1, 1]+[0]*(d-2)
            for j, sign in zip(positions, signs):
                a[j] = sign
            yield a


def small_search():
    # The search uses neither input primality nor roots.
    start = process_time()
    found = {}
    total = 0
    for weight in (3, 5):
        for a in signed_vectors(32, weight):
            total += 1
            norm = int(MODULUS.resultant(fmpz_poly(a)))
            for c in MULTIPLIERS:
                n, remainder = divmod(norm, c)
                if remainder or n <= 193 or n % 3 != 2:
                    continue
                m = ((n-1) & (1-n)).bit_length()-1
                m = min(17, m-int(m % 2 == 0))
                if m < 7 or n >> m >= 1 << m:
                    continue
                if (n, c) in found:
                    continue
                root = extract(a, n)
                if root is not None:
                    found[n, c] = (root, m, a)
    cost = process_time()-start
    labels = sorted({n for n, c in found})
    assert total == 32_540
    counts = Counter()
    for n in labels:
        prime = bool(fmpz(n).is_prime())
        assert prime == (pow(3, (n-1)//2, n) == n-1)
        assert all(p % 64 == 1 for p, _ in fmpz(n).factor())
        keys = tuple(c for c in MULTIPLIERS if (n, c) in found)
        if len(keys) == 2:
            assert not prime
            x, y = (found[n, c][0] for c in keys)
            assert any(1 < gcd(y-pow(x, j, n), n) < n for j in range(1, 64, 2))
        counts[prime, keys] += 1
    print("normalized vectors", total, "pairs", len(found), "distinct", len(labels),
          "CPU seconds", round(cost, 5))
    print("prime and admissible multipliers", dict(counts))
    for n in (257, 7937, 197633):
        for c in MULTIPLIERS:
            if (n, c) in found:
                x, m, a = found[n, c]
                print("example", n, c, m, n >> m, x, [(i, b) for i, b in enumerate(a) if b])
    # Independently scan the same reduced Proth progression using direct powers.
    before = process_time()
    inputs = {1+(k << m) for m in range(7, 18, 2) for k in range(2, 1 << m, 3)}
    direct = {n for n in inputs if pow(fmpz(3), (n-1)//2, n) == n-1}
    duration = process_time()-before
    assert direct.intersection(labels) == {n for n in labels if fmpz(n).is_prime()}
    print("ordinary scan", len(inputs), "primes", len(direct),
          "CPU seconds", round(duration, 5))


def independent_checks():
    rng = Random(193)
    count = 0
    for degree in (2, 4, 8, 16, 32, 64, 128, 256):
        modulus = fmpz_poly([1]+[0]*(degree-1)+[1])
        for _ in range(8):
            a = [rng.randint(-3, 3) for _ in range(degree)]
            norm, b = cofactor(a)
            assert int(modulus.resultant(fmpz_poly(a))) == norm
            assert times(a, b) == [norm]+[0]*(degree-1)
            if norm > 1:
                assert (pow(b[-1], degree, norm)+pow(b[0], degree, norm)) % norm == 0
                if gcd(b[0], norm) == 1:
                    extract(a, norm)
            count += 1
    # Singular common factor: the derivative condition must fail.
    assert extract([5, 0], 25) is None
    print("independent norm and cofactor checks", count)


def lift_checks():
    # Exact distributions on small rings, followed by paired lifts in degree 32.
    for d, width in ((2, 6), (4, 3), (8, 2)):
        modulus = 2*d*(1 << (width-1))
        cyclotomic = fmpz_poly([1]+[0]*(d-1)+[1])
        counts = Counter()
        for v in product(range(1 << width), repeat=d):
            if sum(v) % 2:
                f = int(cyclotomic.resultant(fmpz_poly(list(v))))
                counts[f % modulus] += 1
        expected = {i: 1 << ((d-1)*width) for i in range(1, modulus, 2*d)}
        assert counts == expected
    rng = Random(14081)
    for width in (2, 3, 8, 16, 31, 64):
        step = 1 << width
        for _ in range(12):
            a = [rng.randrange(step) for _ in range(DEGREE)]
            a[0] ^= 1-(sum(a) % 2)
            norm, b = cofactor(a)
            assert norm % 64 == 1
            pivot = next(j for j in range(DEGREE) if b[-j] % 2)
            v = [rng.randrange(2) for _ in a]
            targets = set()
            for _ in range(2):
                lifted = [x+step*y for x, y in zip(a, v)]
                result = int(MODULUS.resultant(fmpz_poly(lifted)))
                predicted = norm+step*DEGREE*times(v, b)[0]
                assert (result-predicted) % (64*step) == 0
                targets.add(result % (64*step))
                v[pivot] ^= 1
            assert len(targets) == 2
    length = (EXPONENT+28+31)//32+13
    assert length == 10_381_040 and 31*length == 321_812_240
    print("three full norm distributions, 72 paired binary lifts")


def forecast():
    # Fixed finite pool. The factor count law and independent inputs are assumptions.
    u = (EXPONENT+28)/34
    p = exp(GAMMA)/u
    print("modeled prime mean", round(p*ELIGIBLE, 9))
    for d in (8, 16, 32, 64, 128, 256):
        _, hi = harmonic_bounds(u, 1/d)
        c = p*(hi-1)
        success = 0
        for j in range(16):
            weight = comb(ELIGIBLE, j)*c**j
            success += weight*(exp((ELIGIBLE-j)*log1p(-c))
                               -exp((ELIGIBLE-j)*log1p(-c-p)))
            if success > 0.5:
                calls = j+1
                per_call = (YEAR-SETUP-(calls+1)*PROOF)/calls
                print("degree", d, "mean composites", round(ELIGIBLE*c, 8),
                      "calls", calls, "chance", round(success, 8),
                      "seconds per call", round(per_call, 2))
                break
        else:
            raise AssertionError("no crossing")
        if d == 256:
            print("one-call union lower", 1-exp(ELIGIBLE*log1p(-p))-ELIGIBLE*c)


def block_check():
    m = EXPONENT
    for d in (32, 128, 256):
        r = [i for i in range(28) if (m+i) % (d//2) == 0 and i % 2 == 1]
        assert r == {32: [9, 25], 128: [25], 256: []}[d]
        assert 5**(d//2) > 2**28
        for i in r:
            q = {9: 65537, 25: 274177}[i]
            assert fmpz(q).is_prime() and pow(2, m+i, q) == q-1
        cap = 193 if d == 32 else d**(d//2)
        for s in (1, 16, 256):
            length = m//(d*s)
            width = (length-2)//d - (d*(s+1)-1).bit_length()
            if width <= 0:
                continue
            assert d*((d*(s+1)-1).bit_length()+width) <= length-2
            # The highest coefficient is forced by the identity after peeling.
            assert cap.bit_length() <= length-1
            print("excluded blocks", d, s, length, width)


if __name__ == "__main__":
    check_class()
    independent_checks()
    small_search()
    lift_checks()
    forecast()
    block_check()
