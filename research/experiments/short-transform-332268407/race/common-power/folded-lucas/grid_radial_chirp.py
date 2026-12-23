"""Share the Proth grid's final address product by geometric multipoint evaluation."""
from math import comb, gcd, lcm, prod
from random import Random
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx

from grid_radial_trace import weighted
from grid_record_pixels import viewer_rows
from proth_eta import COUNT, EXPONENT


def triangle(j):
    return j*(j-1)//2


def chirp_blocks(x, modulus, width, check_points=False):
    """Return all width blocks of width factors, with a common total scale."""
    q = pow(x, 3, modulus)
    a = pow(x, 2, modulus)
    terms = []
    for _ in range(width):
        terms.append(a)
        a = a*q % modulus
    return geometric_blocks(terms, pow(q, width, modulus), modulus, width, check_points)


def geometric_blocks(terms, w, modulus, rows, check_points=False):
    """Evaluate product(1 + term * w^k) on rows k, up to a known scale."""
    width = len(terms)
    if width == 0 or rows < 1:
        raise ValueError("Expected a nonempty rectangle")
    ring = fmpz_mod_poly_ctx(modulus)
    factors = [ring([1, a]) for a in terms]
    while len(factors) > 1:
        level = [factors[j]*factors[j+1] for j in range(0, len(factors)-1, 2)]
        if len(factors) % 2:
            level.append(factors[-1])
        factors = level
    polynomial = factors[0]

    e = max(triangle(width+1), triangle(rows-1))
    # triangle(k-j) = triangle(k) + triangle(j+1) - jk.
    # The offset e makes every exponent nonnegative, even over a ring.
    left = ring([int(polynomial[j])*pow(w, triangle(j+1), modulus)
                 for j in range(width+1)])
    right = ring([pow(w, e-triangle(j), modulus) for j in range(-width, rows)])
    convolution = left*right
    blocks = [int(convolution[width+k]) for k in range(rows)]
    if check_points:
        points = [pow(w, k, modulus) for k in range(rows)]
        values = polynomial.multipoint_evaluate(points)
        for k, value in enumerate(values):
            assert blocks[k] == int(value)*pow(w, e-triangle(k), modulus) % modulus
    scale = pow(w, rows*e-comb(rows, 3), modulus)
    return blocks, scale


def unscale(blocks, scale, modulus):
    """Combine the scaled blocks when x is a unit."""
    value = 1
    for block in blocks:
        value = value*block % modulus
    return value*pow(scale, -1, modulus) % modulus


def address_product(x, modulus, width):
    """Evaluate all width² addresses modulo an integer coprime to x."""
    blocks, scale = chirp_blocks(x, modulus, width)
    return unscale(blocks, scale, modulus)


def direct(x, modulus, length, start=0):
    """Multiply each requested factor once, using the progression's common ratio."""
    term = pow(x, 2+3*start, modulus)
    ratio = pow(x, 3, modulus)
    value = 1
    for _ in range(length):
        value = value*(1+term) % modulus
        term = term*ratio % modulus
    return value


def ring_checks():
    rng = Random(9_884_987)
    cases = 0
    for width in range(1, 21):
        for modulus in (17, 481, 65, 65**3, 257*641, 2**64, 4377):
            x = rng.randrange(1, modulus)
            blocks, scale = chirp_blocks(x, modulus, width, check_points=True)
            expected = direct(x, modulus, width**2)
            assert prod(blocks) % modulus == scale*expected % modulus
            cases += 1
    print("Scaled product checks over modular rings", cases)


def small_grids():
    program = []
    grids = []
    for m in (9, 13, 17, 21):
        for width in (2, 4, 8):
            labels = [1+((2+3*t) << m) for t in range(width**2)]
            assert labels[-1] < 2**(2*m)
            grids.append((m, width, labels))
            program.append(f"process.stdout.write(primeProgression({labels[-1]},"
                           f"{len(labels)},{3 << m}).reverse());")
    pixels = viewer_rows("\n".join(program))
    offset = hits = 0
    for m, width, labels in grids:
        flags = list(pixels[offset:offset+len(labels)])
        offset += len(labels)
        assert flags == [int(fmpz(n).is_prime()) for n in labels]
        hits += sum(flags)
        modulus = prod(labels)
        x = pow(3, 1 << (m-1), modulus)
        value = address_product(x, modulus, width)
        assert value == direct(x, modulus, len(labels))
        selected = prod(n for n, flag in zip(labels, flags, strict=True) if flag)
        assert gcd(value, modulus) == selected
        for n, flag in zip(labels, flags, strict=True):
            assert gcd(value, n) == (n if flag else 1)
            assert (pow(3, (n-1)//2, n) == n-1) == bool(flag)
    assert offset == len(pixels)
    print("Grids, compared pixels, prime appearances", len(grids), offset, hits)


def trace_check():
    # Evaluate a 4×4 progression, retaining only the eight previous trace labels.
    m, d = 13, 9
    labels = [1+((2+3*t) << m) for t in range(8)]
    modulus = prod(labels)
    value = address_product(pow(3, 1 << (m-1), modulus), modulus, 4)
    counts = [weighted(n, d) for n in labels]
    for mask in range(1 << len(labels)):
        indices = [i for i in range(len(labels)) if mask >> i & 1]
        expected = prod(counts[i] for i in indices)
        detected = prod(1+(1 << d)*(3*labels[i]+1)
                        for i in indices if value % labels[i] == 0)
        assert detected == expected
    print("Subsets compared with weighted counts", 1 << len(labels))


def full_length_control():
    # The known divisor makes the starting power cheap only for this control.
    p = 17_953_674_001
    assert fmpz(p).is_prime()
    assert (1+(2+3*2_358_003)*pow(2, EXPONENT, p)) % p == 0
    modulus = 5*7*p
    x = pow(3, pow(2, EXPONENT-1, lcm(4, 6, p-1)), modulus)
    assert x == 504_588_479_686
    width = 8192
    assert width**2 == COUNT
    started = process_time()
    blocks, scale = chirp_blocks(x, modulus, width, check_points=True)
    elapsed = process_time()-started
    w = pow(x, 3*width, modulus)
    for k in (0, width//2, width-1):
        block = direct(x, modulus, width, start=k*width)
        assert blocks[k] == block*pow(w, triangle(width+1)-triangle(k), modulus) % modulus
    residue = unscale(blocks, scale, modulus)
    assert residue == 625_370_952_056 and gcd(residue, modulus) == 1
    print("Addresses, control modulus, product, chirp and multipoint CPU seconds",
          COUNT, modulus, residue, elapsed)
    # The same starting value and modulus, with a literal prefix for comparison.
    width = 512
    direct_times, chirp_times = [], []
    for _ in range(3):
        started = process_time()
        expected = direct(x, modulus, width**2)
        direct_times.append(process_time()-started)
        started = process_time()
        assert address_product(x, modulus, width) == expected
        chirp_times.append(process_time()-started)
    print("Prefix length, median direct and chirp CPU seconds", width**2,
          median(direct_times), median(chirp_times))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ring_checks()
    small_grids()
    trace_check()
    full_length_control()
