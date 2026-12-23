"""Six shared powers for the octic grid and checks on reducing their number."""
from time import process_time
from math import comb, gcd, lcm, prod
from flint import ctx, fmpz, fmpz_poly, nmod_mat
import numpy as np

from grid_octic import FIRST, LAST, LIMIT, R, STEP, value
from grid_strip_holdout import small_primes

QUINTIC = (-4, 29, -48, 44, -32, 14)
DEGREE = 400


def powers(limit, prime):
    """Nonconstant coordinates of X^j modulo g, j=0,...,limit."""
    coefficients = np.array(QUINTIC[:-1], np.int64)*pow(14, -1, prime) % prime
    rows = np.empty((limit+1, 5), np.int64)
    rows[0] = (1, 0, 0, 0, 0)
    for j in range(limit):
        rows[j+1] = np.roll(rows[j], 1)
        rows[j+1, 0] = 0
        rows[j+1] -= rows[j, 4]*coefficients
        rows[j+1] %= prime
    return rows[:, 1:]


def normalize(prime):
    inverse = [0, 1]
    for j in range(2, prime):
        quotient, remainder = divmod(prime, j)
        inverse.append((-quotient*inverse[remainder]) % prime)
    return np.array(inverse, np.int64)


def project(rows, prime):
    """Eliminate the pivot column of the first row from the others."""
    pivot = int(rows[0].argmax())
    assert rows[0, pivot]
    tail = rows[1:]*rows[0, pivot]-rows[1:, pivot, None]*rows[0]
    return np.delete(tail, pivot, axis=1) % prime


def check_powers(limit):
    p, q = 1000003, 1000000007
    assert fmpz(p).is_prime() and fmpz(q).is_prime()
    polynomial = fmpz_poly(list(QUINTIC))
    assert polynomial.factor()[1] == [(polynomial, 1)]
    table = powers(limit, p)
    backup = powers(limit, q)
    inverse = normalize(p)
    checks = retries = 0
    for a in range(1, limit-2):
        rows = project(table[a:], p)
        # Project modulo the next row b for all b<c. Compare directions of c,d.
        b, c = np.triu_indices(len(rows), 1)
        cross = np.cross(rows[b], rows[c]) % p
        assert np.all(cross.any(axis=1))
        pivot = rows.argmax(axis=1)[b]
        indices = np.arange(len(cross))
        left = cross[indices, (pivot+1) % 3]
        right = cross[indices, (pivot+2) % 3]
        keys = (left*inverse[right] % p)
        keys[right == 0] = p
        size = len(rows)
        matrix = np.full((size, size), -1, np.int64)
        matrix[b, c] = keys
        order = matrix.argsort(axis=1)
        sorted_keys = np.take_along_axis(matrix, order, axis=1)
        collisions = (sorted_keys[:, 1:] == sorted_keys[:, :-1]) & (sorted_keys[:, 1:] >= 0)
        for row, index in zip(*np.nonzero(collisions)):
            equal = np.flatnonzero(matrix[row] == sorted_keys[row, index])
            assert len(equal) == 2
            exponents = [a, a+1+row, a+1+equal[0], a+1+equal[1]]
            assert nmod_mat(backup[exponents].tolist(), q).det()
            retries += 1
        checks += comb(size, 3)
    assert checks == comb(limit, 4)
    print("Power sets, backup determinants", checks, retries)


def checkpoints(r, modulus):
    z = pow(fmpz(7), 1 << (3*r), modulus)
    points = []
    for index, coefficient in enumerate(QUINTIC):
        if index:
            z = pow(z, 1 << r, modulus)
        points.append(pow(z, coefficient, modulus))
    return points


def euler(v, points, modulus):
    result = points[-1] % modulus
    for term in reversed(points[:-1]):
        result = pow(result, v, modulus) * (term % modulus) % modulus
    return pow(result, v**3, modulus)


def scaled(r):
    d = 1 << r
    q = 8*d**3
    labels = {}
    for v in range(11, 1100, STEP):
        n = value(d*v)
        if 4*n >= q**3:
            continue
        odd, rem = divmod(n-1, q)
        assert rem == 0 and odd % 2 and n % 7 == 5 and n % 4 == 1
        assert odd % q > n//(q*q)+1
        labels[v] = n
    return labels


def check_batch(r, labels):
    q = 8 << (3*r)
    modulus = fmpz(lcm(*labels.values()))
    points = checkpoints(r, modulus)
    product = fmpz(1)
    expected = 1
    prime_labels = []
    for v, n in labels.items():
        reference = pow(7, (n-1)//2, n)
        assert euler(v, points, fmpz(n)) == reference
        full = euler(v, points, modulus)
        assert full % n == reference
        product = product*(1+full) % modulus
        prime = bool(fmpz(n).is_prime())
        assert (reference == n-1) == prime
        if prime:
            prime_labels.append(v)
            expected *= n
    w = gcd(int(modulus), int(product))
    assert w == expected
    bits = sum(v**3 for v in labels).bit_length()
    assert bits <= r-2 and (w-1) % q == 0
    cube_sum = ((1-w)//q) % (1 << bits)
    assert cube_sum == sum(v**3 for v in prime_labels)
    return prime_labels


def controls():
    batches = total = hits = shared = empty = 0
    for r in range(27, 97, 3):
        labels = scaled(r)
        keys = list(labels)
        primes = []
        for start in range(0, len(keys), 6):
            group = {v: labels[v] for v in keys[start:start+6]}
            found = check_batch(r, group)
            primes.extend(found)
            batches += 1
            empty += int(not found)
            shared += int(lcm(*group.values()) < prod(group.values()))
        total += len(labels)
        hits += len(primes)
        if len(primes) >= 2:
            mixed = dict.fromkeys(primes+keys[:3])
            assert check_batch(r, {v: labels[v] for v in mixed}) == primes
            print("Mixed batch at r, prime labels, sum of cubes", r, primes,
                  sum(v**3 for v in primes))
    assert (total, hits) == (785, 12) and shared and empty
    print("Labels, primes, batches, sharing a divisor, no primes", total, hits,
          batches, shared, empty)


def low_data():
    """Two groups at fixed scale with the same low aggregate data but different decisions."""
    r = 225
    q = 8 << (3*r)
    slices = []
    flags = []
    primes = list(small_primes(LIMIT))
    for group in ((0, 4, 7, 11), (1, 2, 9, 10)):
        labels = {FIRST+60*STEP+2590*i: value((FIRST+60*STEP+2590*i) << r) for i in group}
        modulus = lcm(*labels.values())
        assert modulus == prod(labels.values())
        low = 1
        for n in labels.values():
            assert 4*n < q**3 and (n-1)//q % q > n//(q*q)+1
            assert all(n % p for p in primes)
            assert n % 7 == 5 and (n-1) % (2*q) == q
            endpoint = 1+pow(7, (n-1)//2, 4*q << 232)
            assert endpoint % (4*q) == 2
            low = (low*(endpoint//2)) % (2*q << 232)
        slices.append((((1-modulus)//q) % (1 << 232), (low-1)//(2*q)))
        flags.append(check_batch(r, labels))
    for left, right in zip(*slices):
        assert (left-right) % (1 << 232) == 1 << 231
    assert flags == [[FIRST+60*STEP], []]
    print("Input slices match for 231 bits, prime labels", flags)


def budgets():
    assert (8_803_028*LAST**3).bit_length() <= 111 <= R-2
    assert 5*(LAST.bit_length()-1)+((LAST**3).bit_length()-1) == 226
    assert (14*LAST).bit_length() <= 33 and (5*DEGREE+1) < 2**11
    assert 168 < 2**8 and 5*DEGREE < 2**12
    d = 5*DEGREE
    bound_bits = d*(6+256+(DEGREE-1)*33)+15+256+8*DEGREE
    assert 4*bound_bits < 3*R
    print("Numerator bit bound, max labels for five powers", bound_bits,
          max(s*(DEGREE-s+1) for s in range(1, 6)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    budgets()
    controls()
    low_data()
    check_powers(DEGREE)
    print("CPU seconds", round(process_time()-start, 3))
