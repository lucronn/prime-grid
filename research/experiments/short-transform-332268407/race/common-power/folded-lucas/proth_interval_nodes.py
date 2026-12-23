"""Evaluate the interval locator's intermediate numerator and one mean node."""

from contextlib import contextmanager
from pathlib import Path
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz, nmod_poly

from proth_binary_interval import COUNT, LIMIT, POWER, Q, RING, odd_lcm, offset

PHI = Q * (Q - 1)
P = 1 + (35 << 55)


@contextmanager
def native():
    with TemporaryDirectory() as folder:
        binary = str(Path(folder) / "nodes")
        source = str(Path(__file__).with_suffix(".cpp"))
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", source, "-o", binary], check=True)
        with Popen([binary], stdin=PIPE, stdout=PIPE, text=True) as child:
            def evaluate(*args):
                print(*args, file=child.stdin, flush=True)
                result = child.stdout.readline().split()
                assert len(result) == 2
                return tuple(map(int, result))
            try:
                yield evaluate
            finally:
                child.stdin.close()
                assert child.wait() == 0


def interval():
    odd = odd_lcm(LIMIT)
    while odd % 3 == 0:
        odd //= 3
    h = odd**2
    assert h.bit_length() == 145_228_641
    return h, h << POWER


def early_sections(h, y, direct):
    """Jump the initial zero bits and take the next 16 or 32 ternary digits."""
    y_phi, y_ring = int(y % PHI), int(y % RING)
    beta = 1 + Q*pow(2, POWER + 1, Q)
    first = beta * pow(2, y_phi + 5, RING) % RING
    constant = y_ring + 11
    started = perf_counter()
    a, b = geometric_sum(first, 64, 1, 4096, 2048, RING, (constant, 6))
    a = (a - (COUNT*constant + 3*COUNT*(COUNT-1))*b) % RING
    print("Zero bits, initial numerator and denominator, seconds",
          POWER+1, a, b, round(perf_counter()-started, 5))
    assert (a, b) == direct("zeros", first, constant)
    for zeros, length in [(0, 16), (POWER + 1, 16), (POWER + 1, 32)]:
        radix = 3**length
        y_radix = int(y % radix)
        inv = pow(radix, -1, PHI)
        mark = pow(2, zeros, Q)
        residue = int(h % radix) * pow(2, -1, radix) % radix if zeros else y_radix
        assert residue == y_radix * pow(2, -zeros, radix) % radix
        started = perf_counter()
        num, den = direct(length, y_radix, y_phi, y_ring, residue, inv, mark, 2)
        value = num * pow(den, -1, RING) % RING
        print("Zero bits, trits, r, numerator, denominator, quotient, seconds",
              zeros, length, residue, num, den, value, round(perf_counter()-started, 4))
        # Verify the denominator separately. Each required inverse exists modulo Q².
        common = (1 + Q * (mark * radix % Q)) * pow(2, y_phi + 5, RING) % RING
        _, check = geometric_sum(common, 64, 1, 4096, 2048, RING)
        assert den == check
        assert (num, den) == {
            (0, 16): (1808646840455611, 1972024583877276),
            (POWER+1, 16): (436503130547218, 1326808137639488),
            (POWER+1, 32): (234715243000449, 2212659720068671),
        }[zeros, length]


def batch_inverse(values, p):
    products = [1]
    for value in values:
        products.append(products[-1] * value % p)
    inverse = pow(products[-1], -1, p)
    result = [0] * len(values)
    for index in reversed(range(len(values))):
        result[index] = products[index] * inverse % p
        inverse = inverse * values[index] % p
    assert inverse == 1
    return result


def block_polynomials(step, weight, size, p, linear):
    """Numerator and denominator for sum w^i/(1−t q^i) as polynomials in t."""
    powers = [1]
    for _ in range(size):
        powers.append(powers[-1] * step % p)
    inverses = batch_inverse([1 - power for power in powers[1:]], p)
    den = [1]
    for i in range(1, size + 1):
        coefficient = -den[-1] * powers[i-1] % p
        coefficient *= (1 - powers[size - i + 1]) * inverses[i-1] % p
        den.append(coefficient % p)
    denominator = nmod_poly(den, p)
    # Moment k is the geometric sum with ratio w q^k, including the ratio-one case.
    ratios = [weight * power % p for power in powers[:-1]]
    inverses = batch_inverse([1 - r if r != 1 else 1 for r in ratios], p)
    moment, slope = [], []
    high = pow(weight, size, p)
    for r, inv in zip(ratios, inverses):
        value = size if r == 1 else (1 - high) * inv % p
        moment.append(value)
        if linear:
            slope.append(size*(size-1)//2 if r == 1 else (r*value - size*high)*inv % p)
        high = high * powers[size] % p
    numerator = denominator.mul_low(nmod_poly(moment, p), size)
    if linear:
        derivative = denominator.mul_low(nmod_poly(slope, p), size)
        return numerator, denominator, derivative
    return numerator, denominator


def geometric_values(polynomials, first, stride, points, p):
    """Use i*j = T(i) + T(j+1) − T(i−j), with T(k)=k(k−1)/2."""
    degree = max(poly.degree() for poly in polynomials)
    powers = [1]
    factor = 1
    for _ in range(max(degree+1, points)):
        powers.append(powers[-1] * factor % p)
        factor = factor * stride % p
    inverse = batch_inverse(powers, p)
    kernel = nmod_poly([inverse[delta if delta >= 0 else 1-delta]
                        for delta in range(-degree, points)], p)
    for poly in polynomials:
        terms = []
        base = 1
        for j, value in enumerate(poly.coeffs()):
            terms.append(int(value) * base * powers[j+1] % p)
            base = base * first % p
        transformed = nmod_poly(terms, p) * kernel
        yield [int(transformed[degree+i]) * powers[i] % p for i in range(points)]


def geometric_sum(first, step, weight, size, blocks, p, affine=None):
    polys = block_polynomials(step, weight, size, p, affine is not None)
    values = geometric_values(polys, first, pow(step, size, p), blocks, p)
    numerator, denominator = next(values), next(values)
    if affine is not None:
        constant, slope = affine
        for i, derivative in enumerate(next(values)):
            numerator[i] = ((constant + slope*size*i)*numerator[i] + slope*derivative) % p
    stride = pow(weight, size, p)
    num, den, scale = 0, 1, 1
    for a, b in zip(numerator, denominator):
        num = (num*b + den*a*scale) % p
        den = den*b % p
        scale = scale * stride % p
    assert den
    return num, den


def grid_check():
    p = 1_000_000_007
    for size, blocks in ((1, 1), (1, 17), (3, 5), (25, 2), (64, 127)):
        first, step = 11, 5
        for weight in (1, 128, pow(step, -min(2, size-1), p)):
            num, den = geometric_sum(first, step, weight, size, blocks, p, (11, 6))
            product, total = 1, 0
            for j in range(size * blocks):
                factor = 1 - first * pow(step, j, p)
                total += (11 + 6*j)*pow(weight, j, p)*pow(factor, -1, p)
                product = product * factor % p
            assert den == product and num == total * den % p
    print("Geometric sum small controls passed")


def field_node(y, direct):
    """One F_p-valued node of the outer mean, with B reduced by Euler's theorem."""
    assert fmpz(P).is_prime() and P % 3 == 2
    exponent = y >> 1
    period = 24 << 54  # phi(35 * 2^55)
    b = pow(3, int(exponent % period), P-1)
    z = pow(2, -pow(b, -1, P-1), P)
    assert 2 * pow(z, b, P) % P == 1
    z_y = pow(z, int(y % (P-1)), P)
    first, step, outer = z_y * pow(z, 5, P) % P, pow(z, 6, P), 32 * z_y % P
    started = perf_counter()
    num, den = geometric_sum(first, step, 128, 4096, 2048, P)
    num = num * outer % P
    fast = perf_counter() - started
    started = perf_counter()
    straight = direct("mean", first, step, outer)
    native_time = perf_counter() - started
    assert (num, den) == straight
    print("Prime, B mod p-1, z, inner sum", P, b, z, num * pow(den, -1, P) % P)
    print("Geometric and native linear seconds", round(fast, 5), round(native_time, 5))


if __name__ == "__main__":
    grid_check()
    h, y = interval()
    with native() as direct:
        field_node(y, direct)
        early_sections(h, y, direct)
