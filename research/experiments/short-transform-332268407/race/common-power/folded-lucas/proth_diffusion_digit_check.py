"""Independent full-range H(d) sums via a local law modulo 256."""

from functools import cache
from math import comb
from time import process_time

from flint import ctx, nmod_mat, nmod_poly


MODULUS = 256
DEGREE = 5
CLASSES = 7
WIDTH = CLASSES*DEGREE
DIMENSION = 4*WIDTH+1
TARGET = 332_192_807-3


def ratio(n):
    return 141 + 32*n + 48*(n % 2)


def limit(n):
    value = 1
    while n:
        if n & 1:
            value = value*n*ratio(n//2) % MODULUS
        n >>= 1
    return value


def falling(n, j):
    value = 1
    for i in range(j):
        value *= 2*(n-i)
    return value


def coordinates(function):
    """Interpolate in 2^j n(n-1)...(n-j+1) by forward differences."""
    values = [function(n) for n in range(DEGREE)]
    result = []
    for j in range(DEGREE):
        coefficient, remainder = divmod(values[0], falling(j, j))
        assert not remainder
        result.append(coefficient % MODULUS)
        values = [b-a for a, b in zip(values, values[1:])]
    return result


def vector(prefix):
    row = [0]*DIMENSION
    value = limit(prefix)
    for j in range(DEGREE):
        row[DEGREE*(prefix % CLASSES)+j] = value*falling(prefix, j) % MODULUS
    return nmod_mat(1, DIMENSION, row, MODULUS)


def transfer():
    matrix = nmod_mat(DIMENSION, DIMENSION, MODULUS)
    seed = nmod_mat(DIMENSION, CLASSES, MODULUS)
    ending = coordinates(ratio)
    for residue in range(CLASSES):
        base = residue*DEGREE
        for j, coefficient in enumerate(ending):
            seed[base+j, (2*residue+1) % CLASSES] = coefficient
        for j in range(DEGREE):
            zero = coordinates(lambda n: falling(2*n, j))
            one = coordinates(lambda n: (2*n+1)*ratio(n)*falling(2*n+1, j))
            for a in range(DEGREE):
                matrix[base+a, DEGREE*(2*residue % CLASSES)+j] = zero[a]
                matrix[base+a, 3*WIDTH+DEGREE*((2*residue+1) % CLASSES)+j] = one[a]
    for i in range(3*WIDTH):
        matrix[WIDTH+i, i] = 1
    first = vector(1)
    for i in range(WIDTH):
        matrix[DIMENSION-1, i] = first[0, i]
    matrix[DIMENSION-1, DIMENSION-1] = 1
    return matrix, seed


def bucket_sums(exponent, matrix, seed):
    """Sum H(d) for odd d with d 8^(w(d)-1) <= 29*2^exponent."""
    assert exponent >= 16
    # At step n the first block holds F_n and the last row sums through n-1.
    state = matrix**(exponent-16) * seed
    cut = vector(31)*state
    state = matrix**3 * state
    cut += (vector(29)+vector(30))*state
    state = matrix**14 * state
    raw = [int(state[DIMENSION-1, j]) for j in range(CLASSES)]
    raw[1] = (raw[1]+limit(1)) % MODULUS
    removed = [int(cut[0, j]) for j in range(CLASSES)]
    return raw, removed, [(a-b) % MODULUS for a, b in zip(raw, removed)]


def check_series():
    """Independent logarithmic coefficients by hypergeometric inversion."""
    size = 4*4095+1
    modulus = 1 << 48
    values = [1]
    odd = 1
    for n in range(1, size):
        part = n//(n & -n)
        odd = odd*(2*n-1)*pow(part, -1, modulus) % modulus
        values.append((odd**2 << (2*n.bit_count())) % modulus)
    series = nmod_poly(values, modulus)
    inverse = (series*series*nmod_poly([1, -16], modulus)).inverse_series_trunc(size)
    checksum = 0
    for d in range(1, 4096, 2):
        normalized = int(inverse[4*d]) >> (3*d.bit_count())
        assert normalized % MODULUS == limit(d)
        checksum += normalized*pow(d, -1, 4096) % 4096
    assert checksum == 4_166_464
    print("Independent odd coefficients, 12-bit checksum", 2048, checksum)


def brute(exponent):
    """Walk all admissible prefixes and evaluate the original recurrence modulo 256."""

    @cache
    def a(n):
        if not n:
            return 1
        total = 0
        for i in range(n % 2, min(12, n+1), 2):
            child = (n-i)//2
            shift = 2*i + 3*(child.bit_count()-n.bit_count())
            factor = comb(2*n, i)
            if shift < 0:
                assert factor % (1 << -shift) == 0
                factor >>= -shift
            else:
                factor <<= shift
            total += factor*a(child)
        return total % MODULUS

    counts = [0]*CLASSES
    bounds = 29 << exponent
    pending = [1]
    while pending:
        d = pending.pop()
        if d << (3*(d.bit_count()-1)) > bounds:
            continue
        if d & 1:
            counts[d % CLASSES] += a(4*d)*pow(d, -1, MODULUS)
        pending.extend((2*d, 2*d+1))
    return [x % MODULUS for x in counts]


def main():
    ctx.threads = 1
    started = process_time()
    check_series()
    matrix, seed = transfer()
    for exponent in (16, 17, 18, 20, 24):
        assert bucket_sums(exponent, matrix, seed)[2] == brute(exponent)
    print("Small exponents checked", 5)
    start = process_time()
    raw, removed, result = bucket_sums(TARGET, matrix, seed)
    print("Raw, boundary, result mod 256", raw, removed, result)
    print("Result mod 16", [v % 16 for v in result])
    print("Target CPU, full CPU", round(process_time()-start, 5), round(process_time()-started, 5))


if __name__ == "__main__":
    main()
