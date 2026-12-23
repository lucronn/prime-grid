"""Fourth ternary digit of the signed prime-times-square parity transfer."""
from itertools import product
from math import isqrt, lcm
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_parallel_sqbranch import LARGE_CLASSES, cells81, polynomials81
from grid_parallel_sqjointmarks import J
from grid_parallel_sqphase import step
from grid_thirteen_bands import X, fractions


CHILDREN = (1, 28, 55)
DIRECTIONS = ((1, 1, 22), (1, 28, 76), (1, 55, 49))
PERIOD = 35_958_565_713_216_510


def branch(w, i, modulus):
    return tuple(x % modulus for x in step(w, i))


def cone():
    points = [w for w in product(range(1, 81, 3), repeat=3)
              if sum(x*x for x in w) % 81 == 0]
    index = {w: j for j, w in enumerate(points)}
    moves = np.array([[index[branch(w, i, 81)] for w in points] for i in range(3)])
    turns = np.array([index[tuple(28*x % 81 for x in w)] for w in points])
    assert len(points) == 729 and np.all(turns[turns[turns]] == np.arange(len(points)))
    assert np.array_equal(turns[moves], moves[:, turns])
    return points, index, moves, turns


def predecessors(moves):
    size = moves.shape[1]
    assert np.all(np.bincount(moves.ravel(), minlength=size) == 3)
    return (np.argsort(moves.ravel()) % size).reshape(size, 3).T


def fit(moves, turns):
    """Find a minimal polynomial by scalar probes and verify every projected column."""
    a, b, c = predecessors(moves)
    rng = np.random.default_rng(42)
    state = rng.integers(0, 2**32, len(a), dtype=np.uint32)
    dual = rng.integers(0, 2**32, len(a), dtype=np.uint32)
    state = state[turns] ^ state[turns[turns]]
    witness = state.copy()
    samples = np.zeros(2*len(a)+2, dtype=np.uint32)
    for i in range(len(samples)):
        samples[i] = np.bitwise_xor.reduce(state & dual)
        state = state[a] ^ state[b] ^ state[c]
    poly = X**0
    for bit in range(32):
        f = fractions((samples >> bit) & 1)[0]
        poly = poly*f//poly.gcd(f)
    assert poly.degree() == 307
    words = [(1 << int(k)) ^ (1 << int(turns[k])) for k in turns]
    residual = [0]*len(a)
    incoming = list(zip(a.tolist(), b.tolist(), c.tolist()))
    for bit in poly:
        if bit:
            residual = [x ^ y for x, y in zip(residual, words)]
        words = [words[i] ^ words[j] ^ words[k] for i, j, k in incoming]
    assert not any(residual)
    order = 1
    factors = []
    for factor, power in poly.factor()[1]:
        # A shorter candidate must omit at least one of these factors.
        trial = witness
        observed = np.zeros_like(witness)
        for bit in poly//factor:
            if bit:
                observed ^= trial
            trial = trial[a] ^ trial[b] ^ trial[c]
        assert observed.any()
        length = 2**factor.degree()-1
        for prime, _ in fmpz(length).factor():
            q = int(prime)
            while length % q == 0 and X.pow_mod(length//q, factor) == 1:
                length //= q
        factors.append((factor.degree(), power, length))
        order = lcm(order, length << (power-1).bit_length())
    assert order == PERIOD and X.pow_mod(order, poly) == 1
    assert all(X.pow_mod(order//int(q), poly) != 1 for q, _ in fmpz(order).factor())
    print("Degree, multiplicity, field order", sorted(factors))
    print("Minimal degree, exact period", poly.degree(), order)
    return poly


def weights(poly, bits):
    """For D = 2^(B-1), use the D-th power of the returned polynomial."""
    degree = 1 << (bits-1)
    residue = (pow(3, J, 2*PERIOD*degree)-27)//2
    assert residue % degree == 0
    return X.pow_mod(residue//degree, poly)+1


def direction_outputs(points, index, moves, poly):
    """Three inputs at signed t=1 produce distinct three-child outputs."""
    a, b, c = predecessors(moves)
    initial = np.zeros(len(a), dtype=np.uint8)
    for i, w in enumerate(DIRECTIONS):
        initial[index[w]] = 1 << i
    state = initial.copy()
    difference = np.zeros_like(initial)
    for bit in weights(poly, 1):
        if bit:
            difference ^= state
        state = state[a] ^ state[b] ^ state[c]
    result = np.zeros(81, dtype=np.uint8)
    np.bitwise_xor.at(result, [t for t, _, _ in points], difference)
    correction = result[list(CHILDREN)]
    correction ^= np.bitwise_xor.reduce(correction)
    correction[0] ^= 7
    answers = [((correction >> i) & 1).tolist() for i in range(3)]
    assert answers == [[0, 0, 1], [1, 0, 0], [1, 1, 1]]
    print("Outputs at the three directions", answers)


def binary_fiber(bits):
    """Square roots modulo 2^(B+1) fix x=1 mod 4 uniquely modulo 2^B."""
    scale = 1 << bits
    roots = {x*x % (2*scale): x for x in range(1, scale, 4)}
    return [(t, roots[(2*3**27-4-t*t) % (2*scale)], 2) for t in range(1, scale, 2)]


def small_joint(points, index, moves, poly):
    """Propagate the real starting row and three exchange-symmetrized controls."""
    bits = 4
    size = 1 << bits
    fiber = binary_fiber(bits)
    binary = [(1, 1, size-2)] + fiber + [(x, t, y) for t, x, y in fiber]
    binary = list(dict.fromkeys(binary))
    ids = {v: j for j, v in enumerate(binary)}
    rows = []
    for w in binary:
        outputs = []
        for i in range(3):
            v = branch(w, i, size)
            if v not in ids:
                ids[v] = len(binary)
                binary.append(v)
            outputs.append(ids[v])
        rows.append(outputs)
    n = len(points)
    joint = np.array(rows).T[:, :, None]*n + moves[:, None, :]
    a, b, c = predecessors(joint.reshape(3, -1))
    state = np.zeros(len(a), dtype=np.uint8)
    root = (1, 1, -2)
    for i, j in product(range(3), repeat=2):
        w = step(step(root, i), j)
        first = ids[tuple(x % size for x in w)]
        second = index[tuple(x % 81 for x in w)]
        state[first*n+second] ^= 1
    for _ in range(11):
        state = state[a] ^ state[b] ^ state[c]
    for j, direction in enumerate(DIRECTIONS):
        tt, xx, yy = direction
        for t, x, y in fiber:
            state[ids[t, x, y]*n+index[direction]] ^= 2 << j
            state[ids[x, t, y]*n+index[xx, tt, yy]] ^= 2 << j
    t2 = np.array([v[0] for v in binary])
    t3 = np.array([v[0] for v in points])

    def read(data):
        out = np.zeros((size, 81), dtype=np.uint8)
        np.bitwise_xor.at(out, (t2[:, None], t3[None, :]), data.reshape(-1, n))
        return out[:, CHILDREN]

    original = read(state)
    assert np.all(original[1::2, 0] >> 1 == 7)
    assert not (original[:, 1:] >> 1).any()
    correction = np.zeros_like(state)
    for i, bit in enumerate(weights(poly, bits)):
        if i:
            for _ in range(1 << (bits-1)):
                state = state[a] ^ state[b] ^ state[c]
        if bit:
            correction ^= state
    diff = read(correction)
    target = original ^ diff ^ np.bitwise_xor.reduce(diff, axis=1, keepdims=True)
    assert np.all(target[1::2] >> 1 == [6, 4, 5])
    source, result = original[1::2] & 1, target[1::2] & 1
    print("Binary residues 1,3,...,15, actual source", source.tolist())
    print("At target", result.tolist())
    assert np.all((source ^ result).any(axis=1))
    # Separate computation via elliptic trace polynomials at a reduced exponent.
    table = polynomials81()
    reduced = pow(3, J, 2*PERIOD)
    assert (reduced-27) % 252 == 0
    for exponent, data in ((27, source), (reduced, result)):
        cells = cells81(exponent, table)
        expected = [cells[LARGE_CLASSES.index(min(t, 81-t))] for t in CHILDREN]
        assert np.bitwise_xor.reduce(data, axis=0).tolist() == expected
        print("Elliptic check, exponent, output", exponent, expected)


def separate_family():
    """Construct three individually isolated source cells at a different exponent."""
    prime_index = 4 + 8721*2**59
    assert pow(3, prime_index, PERIOD << 60) == 81
    assert (pow(3, prime_index, 126 << 59)-81) % (126 << 59) == 0
    total = 2*3**81
    assert 2*isqrt(total) < 81 << 60
    for child, k in zip(CHILDREN, (6156, 3672, 3051)):
        t = 1 + (k << 28)
        p = total-t*t
        assert t % 81 == child and p > 0 and fmpz(p).is_prime()
        print("Other exponent, signed source, prime", prime_index, t, p)
    log_prime_bound = 4_000_000_000_000_000_000_000
    # If p <= 10^k, then X=sqrt(4p/3) < 2*3^(11k/10) and 1+ln X < 2k.
    assert log_prime_bound % 10 == 0 and 10**5 < 3**11
    assert 3**50 > 2*log_prime_bound and prime_index > 11*log_prime_bound//10+50


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 144
    start = process_time()
    points, index, moves, turns = cone()
    polynomial = fit(moves, turns)
    direction_outputs(points, index, moves, polynomial)
    small_joint(points, index, moves, polynomial)
    giant = weights(polynomial, 28)
    print("Degree, weight, largest step", giant.degree(), sum(map(int, giant)),
          giant.degree() << 27)
    separate_family()
    print("CPU seconds", round(process_time()-start, 4))
