"""Recover prime-address hits without factoring or enumerating individual candidates."""
from collections import Counter
from math import gcd, isqrt, prod
from operator import mul
from statistics import median
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

from grid_record_level7_predict import pixels
from grid_sphere_shortlift import R, SIZE, U, Y, address_prime, setup
from grid_strip_holdout import small_primes


def tree(values, operation):
    """Balanced product in input order."""
    while len(values) > 1:
        following = [operation(values[i], values[i+1]) for i in range(0, len(values)-1, 2)]
        if len(values) % 2:
            following.append(values[-1])
        values = following
    return values[0]


def block_width(length):
    """Prefer a divisor close to the square root so there is no short tail."""
    root = isqrt(length)
    return next((b for b in range(root, root//2, -1) if length % b == 0), root)


def block_product(base, step, length):
    """Integer rising product by a monic multipoint remainder tree."""
    if not length:
        return fmpz(1)
    width = block_width(length)
    blocks, tail = divmod(length, width)
    poly = tree([fmpz_poly([base+step*i, step]) for i in range(width)], mul)

    def join(left, right):
        return left[0]*right[0], left, right

    nodes = tree([(fmpz_poly([-i*width, 1]),) for i in range(blocks)], join)

    def multiply_at(node, value):
        residue = value % node[0]
        if len(node) == 1:
            return residue[0]
        return multiply_at(node[1], residue)*multiply_at(node[2], residue)

    result = multiply_at(nodes, poly)
    for i in range(tail):
        result *= base+step*(blocks*width+i)
    return result


def compose(first, second):
    """Apply the upper-triangular matrices first and then second."""
    v, h, u = first
    a, b, c = second
    return a*v, a*h+b*u, c*u


def euler_projection(base, step, length, modulus):
    """Return V and R such that R = V*(1+3^((n_i-1)/2)) modulo each n_i."""
    x = pow(fmpz(3), (base-1)//2, modulus)
    z = pow(fmpz(3), step//2, modulus)-1
    ring = fmpz_mod_poly_ctx(modulus)
    width = block_width(length)
    blocks = length//width
    pieces = []
    for i in range(width):
        u = ring([-base-step*i, -step])*int(z)
        pieces.append((ring([step*(i+1), step]), u, u))
    starts = [i*width for i in range(blocks)]
    entries = [f.multipoint_evaluate(starts) for f in tree(pieces, compose)]
    v, h, u = tree(list(zip(*entries)), compose)
    for i in range(blocks*width, length):
        edge = -(base+step*i)*z % modulus
        v, h, u = compose((v, h, u), (int(step*(i+1)), int(edge), int(edge)))
    v, h = fmpz(int(v)), fmpz(int(h))
    return v, (v+x*(v+h)) % modulus


def clean(divisor, weight):
    """Remove the full part supported on primes dividing the scaling factor."""
    bad = divisor.gcd(weight)
    while True:
        more = divisor.gcd(bad*bad)
        if more == bad:
            return divisor//bad
        bad = more


def progressions(base, step, cutoff, last):
    for residue in (1, 5):
        first = cutoff+1+(residue-cutoff-1) % 6
        length = (last-first)//6+1
        if length > 0:
            yield base+step*first, 6*step, length


def prime_product(base, step, cutoff, last):
    """Exact on the shortlift affine family. No loop over addresses."""
    if gcd(base, step) > 1:
        return fmpz(1)
    result = fmpz(1)
    for start, jump, length in progressions(base, step, cutoff, last):
        modulus = block_product(start, jump, length)
        weight, value = euler_projection(start, jump, length, modulus)
        result *= clean(modulus.gcd(value), weight)
    return result


def extract(value, base, step, last):
    """Read count and product, plus individual addresses for up to two hits."""
    if value == 1:
        return 0, 1, ()
    bits = base.bit_length()
    if (base+last*step).bit_length() != bits:
        raise ValueError("The labels must lie in the same dyadic interval")
    hits = (value.bit_length()+bits-1)//bits
    if hits >= bits or hits*last.bit_length() >= bits-1:
        raise ValueError("Insufficient room in the intercept for these address digits")
    product = int(value*pow(step, -hits, base) % base)
    if hits == 1:
        return hits, product, (product,)
    if hits > 2:
        return hits, product, None
    total = int((value-product*step*step-base*base)//(step*base))
    gap = isqrt(total*total-4*product)
    assert gap*gap == total*total-4*product
    return hits, product, ((total-gap)//2, (total+gap)//2)


def readout(hits, product, step, depth, trits, beta, last):
    """Compose the prime-only root-count tag without a factorization."""
    code = 3**(trits-1)
    q = address_prime(last)
    ternary = pow(-pow(4, beta, code), hits, code)
    address = pow((step % q) << depth, hits, q)*product % q
    return ternary+code*((address-ternary)*pow(code, -1, q) % q)


def direct_euler(base, step, addresses):
    result = fmpz(1)
    for a in addresses:
        n = fmpz(base+step*a)
        if pow(fmpz(3), n//2, n) == n-1:
            result *= n
    return result


def controls():
    counts = Counter()
    for r, cutoff, last in ((50, 11, 22), (90, 23, 46), (150, 53, 106), (201, 89, 178)):
        addresses = [p for p in small_primes(last) if p > cutoff]
        for shift in range(40):
            depth = (3, 7, 17, 31)[shift % 4]
            beta = (1, 2, 4, 5)[shift % 4]
            unit = 1 if shift % 3 else addresses[shift % len(addresses)]
            base, step = setup(r, cutoff, last, depth, 4, beta, unit, shift)
            counts["common divisor"] += gcd(base, step) > 1
            result = prime_product(base, step, cutoff, last)
            assert result == direct_euler(base, step, addresses)
            hits, product, found = extract(result, base, step, last)
            expected = tuple(a for a in addresses if fmpz(base+step*a).is_prime())
            assert hits == len(expected) and product == prod(expected)
            if hits <= 2:
                assert found == expected
            tag = readout(hits, product, step, depth, 4, beta, last)
            modulus = 27*address_prime(last)
            assert tag == prod(1+((base+step*a) << depth) for a in expected) % modulus
            counts["grids"] += 1
            counts[hits] += 1
            for start, jump, length in progressions(base, step, cutoff, last):
                row = [start+jump*i for i in range(length)]
                p = block_product(start, jump, length)
                assert p == prod(row)
                v, residual = euler_projection(start, jump, length, p)
                for n in row:
                    assert (residual-v*(1+pow(3, n//2, n))) % n == 0
                g = p.gcd(residual)
                counts["extra weight"] += g != clean(g, v)
                counts["extra saturation"] += g//g.gcd(v) != clean(g, v)
                counts["positions"] += length
    print("Verified", dict(counts))


def repeated_prime():
    """At 77 and 143 the weight misses one copy of the prime eleven."""
    base, step = setup(136, 73, 146, 17, 4, 1, 1, 4)
    b, c, length = list(progressions(base, step, 73, 146))[1]
    assert (b-base)//step == 77 and length == 12
    p = block_product(b, c, length)
    v, residual = euler_projection(b, c, length, p)
    raw = p.gcd(residual)
    expected = base+113*step
    assert raw//raw.gcd(v) == 11*expected and clean(raw, v) == expected
    assert pixels((77, 113, 143)) == {77: 0, 113: 1, 143: 0}
    assert fmpz(expected).is_prime() and prime_product(base, step, 73, 146) == expected
    print("Single division leaves extra factor 11, clean address", 113)


def compare():
    for r, cutoff in ((126, 31), (240, 101), (420, 223)):
        last = 2*cutoff
        addresses = [p for p in small_primes(last) if p > cutoff]
        base, step = setup(r, cutoff, last, 17, 5, 1, 1, 0)
        times = [[], []]
        for trial in range(3):
            for shared in (bool(trial % 2), not bool(trial % 2)):
                start = process_time()
                if shared:
                    projected = prime_product(base, step, cutoff, last)
                else:
                    direct = direct_euler(base, step, addresses)
                times[shared].append(1000*(process_time()-start))
            assert direct == projected
        a, b = map(median, times)
        lengths = [length for _, _, length in progressions(base, step, cutoff, last)]
        print("Bits, AP lengths, direct addresses, CPU ms Euler/shared and ratio",
              base.bit_length(), lengths, len(addresses), round(a, 4), round(b, 4), round(b/a, 2))


def costs():
    assert (R, U, Y, SIZE) == (166_096_403, 218_000_000, 110_000_000, 5_715_127)
    bits = 2*R+5
    assert SIZE*U.bit_length() < bits-1
    for _, _, length in progressions(1, 1, Y, U):
        assert length == 18_000_000
        width = block_width(length)
        assert width == 4000 and length == 4500*width
        bytes_needed = ((bits-1)*length+7)//8
    print("Minimum dense residue bytes, block coefficient bytes, intercept squares",
          bytes_needed, width*bytes_needed, bits-2)
    print("Time for intercept-square writes at 320 GB/s in device years",
          2*bytes_needed*(bits-2)/(320e9*365.25*86400))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    controls()
    repeated_prime()
    compare()
    costs()
    print("CPU seconds excluding Node", round(process_time()-start, 3))
