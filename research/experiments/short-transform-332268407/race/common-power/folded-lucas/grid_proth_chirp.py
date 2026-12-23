"""A single modular power followed by a geometric sum-product over 2^26 labels."""
from math import comb, prod, gcd
from statistics import median
from time import process_time, process_time_ns

import numpy as np
from flint import ctx, fmpz, fmpz_mod_poly_ctx

from proth_eta_band34 import COUNT, EXPONENT, records
from proth_eta_wide import AVAILABLE


def geometric_polynomial(ring, ratio, count, modulus):
    """Form the monic product of X + ratio^i by doubling the index range."""
    poly = ring([1, 1])
    size = 1
    scale = ratio
    while size < count:
        # Multiplying every root by scale multiplies coefficient i by scale^(size-i).
        terms = poly.coeffs()
        factor = 1
        for i in range(size-1, -1, -1):
            factor = factor*scale % modulus
            terms[i] *= factor
        poly *= ring(terms)
        scale = scale*scale % modulus
        size *= 2
    return poly


def chirp(poly, z, size, ring, modulus):
    """Evaluate at z^(3*size*j-1), j from 1 through size, up to unit factors."""
    w = pow(z, 3*size, modulus)
    # List w^i as well as w^(i*(i+1)/2) to avoid any inversions.
    kernel = [1]
    for _ in range(1, 2*size):
        kernel.append(kernel[-1]*w % modulus)
    terms = poly.coeffs()[::-1]
    weight = 1
    for i in range(size):
        weight = weight*z*kernel[size-1-i] % modulus
        terms[i+1] *= weight
    for i in range(1, 2*size):
        kernel[i] = kernel[i-1]*kernel[i] % modulus
    result = ring(terms)*ring(kernel)
    return [int(result[i]) for i in range(size, 2*size)]


def combined(z, size, modulus):
    ring = fmpz_mod_poly_ctx(modulus)
    poly = geometric_polynomial(ring, pow(z, 3, modulus), size, modulus)
    return chirp(poly, z, size, ring, modulus)


def reduce_product(values, modulus):
    result = 1
    for value in values:
        result = result*value % modulus
    return result


def shared(z, size, modulus):
    return gcd(modulus, reduce_product(combined(z, size, modulus), modulus))


def direct(z, size, modulus):
    # Use the same single power. Traverse each multiplier 2+3t directly.
    current = pow(z, 2, modulus)
    step = pow(z, 3, modulus)
    result = 1
    for _ in range(size*size):
        result = result*(1+current) % modulus
        current = current*step % modulus
    return gcd(modulus, result)


def check_ring():
    examples = terms = 0
    for modulus in (17, 25, 65, 77, 121, 255, 4097):
        for z in range(1, 19):
            if gcd(z, modulus) > 1:
                continue
            for size in (1, 2, 4, 8, 16):
                results = combined(z, size, modulus)
                base = pow(z, 3*size, modulus)
                for h, actual in enumerate(results):
                    target = pow(z, 3*size*(h+1)-1, modulus)
                    expected = prod(target+pow(z, 3*i, modulus) for i in range(size))
                    scale = pow(z, size, modulus)*pow(base, size*(size-1)//2+h*(h+1)//2, modulus)
                    assert actual == expected*scale % modulus
                    terms += 1
                assert gcd(modulus, reduce_product(results, modulus)) == direct(z, size, modulus)
                examples += 1
    assert (examples, terms) == (520, 3224)
    print("Unit cases, checked scaled values", examples, terms)


def check_selection():
    checks = detected = draws = 0
    for m in range(9, 32, 2):
        size = 1 << min(5, (m-2)//2)
        labels = [1+((2+3*i) << m) for i in range(size*size)]
        assert max(labels) < 1 << (2*m)
        prime = [bool(fmpz(n).is_prime()) for n in labels]
        assert prime == [pow(3, (n-1)//2, n) == n-1 for n in labels]
        for start in range(0, len(labels), 8):
            # A smaller batch can still use the polynomial for the whole family.
            group = labels[start:start+8]
            modulus = prod(group)
            z = pow(3, 1 << (m-1), modulus)
            result = shared(z, size, modulus)
            wanted = prod(n for n, flag in zip(group, prime[start:start+8]) if flag)
            assert result == wanted
            checks += len(group)
            detected += sum(prime[start:start+8])
            draws += 1
    assert (draws, checks, detected) == (1320, 10_560, 1531)
    print("Reduced batches, labels, primes", draws, checks, detected)


def median_time(method, z, size, modulus, repeat):
    durations = []
    for _ in range(repeat):
        then = process_time_ns()
        answer = method(z, size, modulus)
        durations.append((process_time_ns()-then)/1e6)
    return answer, median(durations)


def explicit_grid(z, size, q):
    """All 67 million entries, 32 rows at a time. Use q < 2^32 to avoid overflow."""
    assert size % 32 == 0 and q < 1 << 32
    a = np.array([pow(z, 2+3*i, q) for i in range(size)], dtype=np.uint64)
    b = np.array([pow(z, 3*size*i, q) for i in range(size)], dtype=np.uint64)
    value = 1
    for start in range(0, size, 32):
        block = (1+b[start:start+32, None]*a) % q
        flat = block.ravel()
        while len(flat) > 1:
            flat = (flat[::2]*flat[1::2]) % q
        value = value*int(flat[0]) % q
    return value


def full_range():
    size = 8192
    assert COUNT == size*size
    t, q = next(records())
    assert fmpz(q).is_prime() and (1+(2+3*t)*pow(2, EXPONENT, q)) % q == 0
    z = pow(3, pow(2, EXPONENT-1, q-1), q)
    started = process_time()
    raw = explicit_grid(z, size, q)
    ordinary = 1000*(process_time()-started)
    started = process_time()
    folded = reduce_product(combined(z, size, q), q)
    power = size*comb(size, 2)+comb(size+1, 3)
    weight = size*size+3*size*comb(size, 2)+3*size*power
    normalized = folded*pow(z, -weight, q) % q
    fast = 1000*(process_time()-started)
    assert raw == normalized == 1_243_411_985
    print("Archived label, q, z, all multipliers, remainder", t, q, z, size*size, raw)
    print("Single small modulus, direct ms, chirp ms, ratio", ordinary, fast, ordinary/fast)


def nested(m, positions):
    labels = [1+((2+3*j) << m) for j in positions]
    modulus = prod(labels)
    z = pow(3, 1 << (m-1), modulus)
    return shared(z, 8192, modulus)


def separate(m, positions):
    labels = [1+((2+3*j) << m) for j in positions]
    return prod(n for n in labels if pow(3, (n-1)//2, n) == n-1)


def end_to_end(count):
    m = 31
    positions = [i*(COUNT-1)//(count-1) for i in range(count)]
    labels = [1+((2+3*j) << m) for j in positions]
    assert max(labels) < 1 << (2*m)
    primes = [i for i, n in zip(positions, labels) if fmpz(n).is_prime()]
    expected = {16: [], 21: [6_710_886, 43_620_760, 46_976_204, 63_753_419]}
    assert primes == expected[count]
    reference = prod(1+((2+3*i) << m) for i in primes)
    times = {nested: [], separate: []}
    for i in range(3):
        for method in ((nested, separate) if i % 2 else (separate, nested)):
            before = process_time_ns()
            actual = method(m, positions)
            times[method].append((process_time_ns()-before)/1e6)
            assert actual == reference
    print("All multipliers, batch bits, prime indices", prod(labels).bit_length(), primes)
    print("Full chirp and direct ms", median(times[nested]), median(times[separate]))


def costs():
    m = EXPONENT
    side = 8192
    assert 3*COUNT-1 < 1 << 28 and (m % 2, side**2) == (1, COUNT)
    one_write = m*3_840_000/8
    print("Lower estimates for full batch, TB per residue, EB for two arrays",
          one_write/1e12, one_write*(3*side+1)/1e18)
    print("Power alone, lower years and writes in budget",
          (m-1)*one_write/(320e9*365*86400), int(AVAILABLE*320e9/one_write))


def benchmark():
    m = 31
    labels = [1+((2+3*i) << m) for i in range(16)]
    truth = prod(n for n in labels if fmpz(n).is_prime())
    assert truth > 1
    modulus = prod(labels)
    z = pow(3, 1 << (m-1), modulus)
    for size in (8, 32, 128, 512):
        answer, fast = median_time(shared, z, size, modulus, 3)
        assert answer == truth
        print("Side, covered, shared ms", size, size*size, fast)
        ordinary, slow = median_time(direct, z, size, modulus, 3 if size <= 128 else 1)
        assert ordinary == answer
        print("Linear ms and ratio", slow, slow/fast)
    print("Test batch bits, winning labels", modulus.bit_length(),
          [n for n in labels if truth % n == 0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    check_ring()
    check_selection()
    benchmark()
    full_range()
    end_to_end(16)
    end_to_end(21)
    costs()
    print("CPU seconds", process_time()-started)
