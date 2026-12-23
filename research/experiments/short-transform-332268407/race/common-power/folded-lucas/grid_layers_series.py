"""One exact rational-series bitmap and a shared point evaluation for 32 layers."""

from itertools import product
from math import gcd, lcm
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_binary_interval import COUNT, LIMIT, POWER, offset
from proth_interval_nodes import batch_inverse, block_polynomials, geometric_sum, interval


LAYERS = 32
WEIGHT = 1 << LAYERS
PRIME = 576_460_752_303_405_479


def annihilator(x, modulus, layers):
    """Evaluate a product with 2^layers monomials using layers successive factors."""
    result = 1
    for _ in range(layers):
        result = result*(1+x) % modulus
        x = pow(x, 4, modulus)
    return result


def grid_point(starts, step, width, blocks):
    """Use the same rational block for every layer and one multipoint tree."""
    polynomials = block_polynomials(step, WEIGHT, width, PRIME, False)
    ring = fmpz_mod_poly_ctx(PRIME)
    stride = pow(step, width, PRIME)
    nodes = []
    for start in starts:
        value = start
        for _ in range(blocks):
            nodes.append(value)
            value = value*stride % PRIME
    numerators, denominators = [
        ring([int(c) for c in poly.coeffs()]).multipoint_evaluate(nodes)
        for poly in polynomials
    ]
    inverses = batch_inverse([int(v) for v in denominators], PRIME)
    multiplier = pow(WEIGHT, width, PRIME)
    total = 0
    for layer in range(len(starts)):
        row = 0
        for j in reversed(range(layer*blocks, (layer+1)*blocks)):
            row = (row*multiplier + int(numerators[j])*inverses[j]) % PRIME
        total += row << layer
    return total % PRIME


def separate_points(starts, step):
    total = 0
    for t, a in enumerate(starts):
        numerator, denominator = geometric_sum(a, step, WEIGHT, 4096, 2048, PRIME)
        total += (numerator*pow(denominator, -1, PRIME)) << t
    return total % PRIME


def alias_check(y, q):
    """Construct an earlier all-zero control, preserving value and Taylor data."""
    assert q % 4 == 3 and PRIME == 2*q + 1
    assert 2*(POWER-63) > y.bit_length()+62
    assert 59*1_000_002 < 145_228_641
    for depth in (0, 1, 2, 8):
        period = (PRIME-1)*PRIME**depth
        order = q-1 if depth == 0 else lcm(q-1, (PRIME-1)*PRIME**(depth-1))
        assert order % 4 == 2
        odd = order//2
        delta = odd*pow(2, POWER-64, order) % order
        assert delta == 0 and odd.bit_length()+POWER-64 < y.bit_length()-1
        e = int(y % (2*order))//2
        earlier = (e-delta) % order
        assert pow(3, e, period) == pow(3, earlier, period)
    print("Checked field phase controls through Taylor depth exponent", depth)


def point_check():
    _, y = interval()
    q = (PRIME-1)//2
    assert fmpz(PRIME).is_prime() and fmpz(q).is_prime() and q > LIMIT
    assert pow(2, q, PRIME) == 1
    alias_check(y, q)
    phase = pow(2, int(y % q), PRIME)
    starts = []
    for _ in range(LAYERS):
        starts.append(32*phase % PRIME)
        phase = pow(phase, 4, PRIME)
    assert len(set(starts)) == LAYERS
    step = 64
    timings = [[], []]
    values = set()
    for rotation in range(3):
        for method in (rotation % 2, 1-rotation % 2):
            start = process_time()
            value = (grid_point(starts, step, 16384, 512) if method == 0
                     else separate_points(starts, step))
            timings[method].append(process_time()-start)
            values.add(value)
    assert len(values) == 1
    # Evaluate the requested monomial phase as well, using only small residues.
    base = pow(3, int((y >> 1) % (q-1)), q)
    index = int(y % q)*annihilator(base, q, LAYERS) % q
    print("Series, index mod order, shifted value", value, index, value*pow(2, -index, PRIME) % PRIME)
    print("Median CPU seconds shared, separate", *(round(median(t), 4) for t in timings))


def scaled():
    """Check common signs and the aggregate prime product, including shared divisors."""
    tests = primes = 0
    for size in (1, 2, 4, 8):
        h = lcm(*(i for i in range(1, 6*size) if i % 6 in (1, 5)))**2
        m = (h.bit_length()+64) | 1
        y = h << m
        e = y//2
        modulus = expected = 1
        for j in range(size):
            a = offset(j)
            for t in range(LAYERS):
                n = 1 + ((y//a) << (2*t))
                assert n < 2**(2*m) and gcd(n, y) == 1
                prime = bool(fmpz(n).is_prime())
                assert prime == (pow(3, (n-1)//2, n) == n-1)
                x = pow(3, e, n)
                assert prime == (annihilator(x, n, LAYERS) == 0)
                first = pow(x, 2**63, n) == 1
                assert int(prime) == first - (x == 1)
                modulus *= n
                if prime:
                    expected *= n
                tests += 1
                primes += prime
        x = pow(3, e, modulus)
        assert gcd(modulus, annihilator(x, modulus, LAYERS)) == expected
        large = gcd(modulus, pow(x, 2**63, modulus)-1)
        assert large // gcd(modulus, x-1) == expected
    print("Scaled labels, primes", tests, primes)


def support_checks():
    # Exhaust all signed polynomials up to degree seven for the first two layers.
    best = 9
    valid = 0
    for row in product((-1, 0, 1), repeat=8):
        if not sum(row) or sum(row[::2]) != sum(row[1::2]):
            continue
        if row[:4] != row[4:]:
            continue
        best = min(best, sum(c != 0 for c in row))
        valid += 1
    assert best == 4
    assert 64*4**11 < 332_192_815 < 64*4**12
    print("Signed controls, admissible, minimum terms", 3**8, valid, best)
    print("Full degree, number of terms", (4**LAYERS-1)//3, 2**LAYERS)


if __name__ == "__main__":
    ctx.threads = 1
    support_checks()
    scaled()
    point_check()
