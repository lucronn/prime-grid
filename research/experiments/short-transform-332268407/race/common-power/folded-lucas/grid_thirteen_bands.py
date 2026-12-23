"""Jump to e=332192833 on the 13x² grid, retaining one to five ternary digits."""
from hashlib import sha256
from time import process_time

from flint import ctx, nmod_poly
import numpy as np

from grid_thirteen_certificate import E, is_prime_on_progression, odd_root
from grid_twist_thirteen import A, B, GRAM, S, SEED, points
from proth_eta_window import multiply, rational_degree, section

K = (E-5)//2
X = nmod_poly([0, 1], 2)


def codes(rows, modulus):
    """Identify opposite vectors since the observed coordinate is squared."""
    place = np.array([1, modulus, modulus**2])
    return np.minimum((rows % modulus) @ place, ((-rows) % modulus) @ place)


def orbit(modulus):
    """Reach the norm-eight vectors under the one-step and two-step return maps."""
    moves = [B @ S * pow(2, -1, modulus) % modulus,
             B @ A * pow(4, -1, modulus) % modulus,
             B @ A @ S * pow(4, -1, modulus) % modulus]
    rows = np.array([SEED])
    while True:
        images = np.vstack([rows] + [rows @ op.T % modulus for op in moves])
        keys, index = np.unique(codes(images, modulus), return_index=True)
        if len(index) == len(rows):
            break
        rows = images[index]
    assert len(rows) == modulus**2//3
    assert np.all(np.sum(rows * (rows @ GRAM), axis=1) % modulus == 8 % modulus)
    inverse = []
    for op in moves:
        destination = np.searchsorted(keys, codes(rows @ op.T, modulus))
        assert np.array_equal(np.sort(destination), np.arange(len(keys)))
        inverse.append(np.argsort(destination))
    start = np.zeros(len(rows), np.uint8)
    start[np.searchsorted(keys, codes(SEED, modulus))] = 1
    return rows[:, 0]**2 % modulus, inverse, start


def advance(now, previous, inverse):
    direct, left, right = inverse
    return now[direct] ^ previous[left] ^ previous[right]


def project(state, square, index, modulus):
    values = pow(4, index, modulus)*(32-13*square[state != 0]) % modulus
    return np.bincount(values, minlength=modulus) % 2


def scaled_selection():
    """Recover a single prime using only the column parities until the final test."""
    e, r = 19, 5
    k = (e-5)//2
    modulus = 3**r
    square, inverse, start = orbit(modulus)
    now, previous = start, np.zeros_like(start)
    for _ in range(k):
        now, previous = advance(now, previous, inverse), now
    result = project(now, square, k, modulus)
    assert result[1] == 1
    x = odd_root(e, r)
    assert 13*x*x < (1 << e) < 13*modulus**2
    n = (1 << e)-13*x*x
    assert is_prime_on_progression(n, r)
    print("Isolated x and certified n at e=19", x, n)


def fractions(bits):
    """Fit a binary recurrence from index zero, using the lab's bit-one reader."""
    packed = int.from_bytes(np.packbits(bits, bitorder="little"), "little")
    degree, numerator, denominator = rational_degree(packed << 1, len(bits))
    coefficients = [int(bit) for bit in format(denominator, f"0{degree+1}b")]
    return nmod_poly(coefficients, 2), numerator >> 1, denominator


def one_bit(bits):
    """Independent scalar readout by repeatedly selecting even or odd coefficients."""
    poly, numerator, denominator = fractions(bits)
    degree = poly.degree()
    for digit in bin(K)[2:][::-1]:
        numerator = section(multiply(numerator, denominator, 2*degree), 2, int(digit))
    return poly, numerator & 1


def solve(modulus):
    square, inverse, start = orbit(modulus)
    # Freeze the normalized column at its final position throughout the recurrence.
    target = (13*square-32+pow(4, -K, modulus)) % modulus == 0
    selectors = np.random.default_rng(123).integers(0, 256, len(start), dtype=np.uint8)
    length = len(start)+80
    samples = np.empty(length, np.uint8)
    strip = np.empty(length, np.uint8)
    now, previous = start, np.zeros_like(start)
    for k in range(length):
        samples[k] = np.bitwise_xor.reduce(np.negative(now) & selectors)
        strip[k] = np.bitwise_xor.reduce(now[target])
        if k <= 13:
            x = points(5+2*k)[0]
            direct = np.bincount(((32 << (2*k))-13*x*x) % modulus, minlength=modulus)
            assert np.array_equal(project(now, square, k, modulus), direct % 2)
        now, previous = advance(now, previous, inverse), now

    # Sampled linear combinations only propose the polynomial. Verify every coordinate.
    polynomial = nmod_poly([1], 2)
    for shift in range(4):
        extra = fractions((samples >> shift) & 1)[0]
        polynomial = polynomial*extra//polynomial.gcd(extra)
    scalar, bit = one_bit(strip)
    assert polynomial % scalar == 0
    assert length >= 2*polynomial.degree()
    weights = X.pow_mod(K, polynomial)
    check = np.zeros_like(start)
    history = np.zeros_like(start)
    state = np.zeros_like(start)
    now, previous = start, np.zeros_like(start)
    for i in range(polynomial.degree()+1):
        if polynomial[i]:
            check ^= now
            history ^= previous
        if weights[i]:
            state ^= now
        now, previous = advance(now, previous, inverse), now
    assert not check.any() and not advance(check, history, inverse).any()
    # The two consecutive zero sums imply the recurrence at all future indices.
    result = project(state, square, K, modulus)
    assert result[1] == bit and result.sum() % 2 == 1
    print("Modulus, states, vector order, fixed column order, odd bins, bit at 1",
          modulus, len(start), polynomial.degree(), scalar.degree(), result.sum(), bit)
    return result


def check():
    scaled_selection()
    previous = np.array([1])
    for r in range(1, 6):
        result = solve(3**r)
        assert np.array_equal(result.reshape(3, -1).sum(axis=0) % 2, previous)
        previous = result
    print("Odd residues", np.flatnonzero(result).tolist())
    print("Odd residues n = 1 mod 3", int(result[1::3].sum()))
    digest = sha256(np.packbits(result, bitorder="little")).hexdigest()
    assert digest == "07dfe2f73de57b97d1026119deb6ff035204a90060d58b143f5cac8cc7e80731"
    print("SHA-256", digest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check()
    print("CPU seconds", round(process_time()-start, 3))
