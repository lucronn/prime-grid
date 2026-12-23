"""Enumerate 5-subsets by four odd power sums plus a 13-bit XOR check."""

import ctypes
from collections import defaultdict
from functools import cache
from itertools import combinations
from operator import index
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx, fq_default_ctx, fq_default_poly_ctx

from grid_parallel_pelldiskmidpowers import readings
from grid_parallel_pellproject import word
from grid_scalar_double import compile_native

FIELD_SIZE = 1 << 24
MODULUS = 0x101E6A9
CHECK_SIZE = 1 << 13
SAMPLE_SIZE = 9_156_169


def mul(x, y):
    """Multiply polynomial-basis integer words in FLINT's binary field."""
    answer = 0
    while y:
        if y & 1:
            answer ^= x
        y >>= 1
        x <<= 1
        if x & FIELD_SIZE:
            x ^= MODULUS
    return answer


def divide(x, y):
    if not y:
        raise ZeroDivisionError
    u, v = y, MODULUS
    a, b = 1, 0
    while u != 1:
        shift = u.bit_length() - v.bit_length()
        if shift < 0:
            u, v = v, u
            a, b = b, a
            shift = -shift
        u ^= v << shift
        a ^= b << shift
    return mul(a, x)


def locator_family(odd):
    """Return a, b, d, D, B for the pencil b+lambda D, d+lambda B."""
    a, p3, p5, p7 = map(int, odd)
    a2 = mul(a, a)
    a3 = mul(a, a2)
    D = p3 ^ a3
    B = p5 ^ mul(a2, p3)
    C = p7 ^ mul(a, mul(p3, p3)) ^ mul(a2, p5) ^ mul(a3, mul(a2, a2))
    b = divide(C, B) if B else 0
    d = divide(C, D) if D and not B else 0
    return a, b, d, D, B


def small_list(tags, checks, family, target):
    a, b, d, D, B = family
    if len(set(tags)) != len(tags):
        raise ValueError("Tags must be distinct")
    if not D and not B:
        return [], 0
    c = D ^ mul(a, b)
    e = B ^ mul(D, b) ^ mul(a, d)
    direction = (D, mul(a, D), B, mul(D, D) ^ mul(a, B))
    bins = defaultdict(list)
    for i, x in enumerate(map(int, tags)):
        numerator = 1
        for coeff in (a, b, c, d, e):
            numerator = mul(numerator, x) ^ coeff
        denominator = 0
        for coeff in direction:
            denominator = mul(denominator, x) ^ coeff
        if denominator:
            bins[divide(numerator, denominator)].append(i)
    matches = []
    total = 0
    for indices in bins.values():
        if len(indices) == 5:
            total += 1
            if np.bitwise_xor.reduce(checks[indices]) == target:
                matches.append(tuple(indices))
    return matches, total


@cache
def native():
    with TemporaryDirectory() as folder:
        path = compile_native(
            folder, "grid_parallel_pelldiskmiddenselist", "-shared", "-fPIC"
        )
        lib = ctypes.CDLL(path)

    def array(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=1, flags="C_CONTIGUOUS")

    word_type = ctypes.c_uint32
    lib.locate.argtypes = [
        array(np.uint32),
        array(np.uint16),
        word_type,
        array(np.uint32),
        word_type,
        array(np.uint64),
        ctypes.POINTER(word_type),
    ]
    lib.locate.restype = ctypes.c_int
    return lib


def large_list(tags, checks, family, target):
    params = np.asarray(family, dtype=np.uint32)
    pairs = np.empty(len(tags), dtype=np.uint64)
    total = ctypes.c_uint32()
    count = native().locate(
        tags, checks, len(tags), params, target, pairs, ctypes.byref(total)
    )
    if count < 0:
        raise ValueError(
            "Tags must be distinct nonzero field elements and checks must fit 13 bits"
        )
    groups = defaultdict(list)
    for pair in map(int, pairs[:count]):
        groups[pair >> 32].append(pair & 0xFFFFFFFF)
    return [tuple(sorted(group)) for group in groups.values()], total.value


def words(values, dtype, low, high):
    data = np.asarray(values)
    if data.ndim != 1 or (
        data.size
        and (
            data.dtype.kind not in "iu"
            or int(data.min()) < low
            or int(data.max()) >= high
        )
    ):
        raise ValueError(
            f"Expected a one-dimensional integer array with entries in [{low}, {high})"
        )
    return np.ascontiguousarray(data, dtype=dtype)


def decode_five(tags, checks, odd_sums, target_check):
    """List matching 5-tuples of zero-based indices, each in ascending order.

    Tags are distinct nonzero GF(2^24) words. The four field words in
    odd_sums have powers 1, 3, 5 and 7. Checks and target_check are 13-bit
    integers. Large calls compile and load a temporary native helper once.
    """
    tags = words(tags, np.uint32, 1, FIELD_SIZE)
    checks = words(checks, np.uint16, 0, CHECK_SIZE)
    odd = words(odd_sums, np.uint32, 0, FIELD_SIZE)
    target = index(target_check)
    if len(tags) != len(checks) or len(odd) != 4 or not 0 <= target < CHECK_SIZE:
        raise ValueError(
            "Expected equal tag and check counts, four odd sums and one 13-bit target"
        )
    family = locator_family(odd)
    algorithm = small_list if len(tags) < 4096 else large_list
    return algorithm(tags, checks, family, target)[0]


def probe(tags, checks, indices, field):
    values = readings([int(tags[i]) for i in indices], field, 4)
    check = 0
    for i in indices:
        check ^= int(checks[i])
    return tuple(map(word, values)), check


def checked_field():
    field = fq_default_ctx(2, 24, "a")
    assert sum(int(c) << i for i, c in enumerate(field.modulus().coeffs())) == MODULUS
    order = FIELD_SIZE - 1
    assert order == 3**2 * 5 * 7 * 13 * 17 * 241 and field.gen() ** order == 1
    assert all(field.gen() ** (order // d) != 1 for d in (3, 5, 7, 13, 17, 241))
    return field


def exhaustive(field):
    """Reference lists by enumeration in the 16-element subfield."""
    root = field.gen() ** ((FIELD_SIZE - 1) // 15)
    tags = [word(root**i) for i in range(15)]
    checks = [0] * 15
    reference = defaultdict(list)
    for subset in combinations(range(15), 5):
        odd, _ = probe(tags, checks, subset, field)
        reference[odd].append(subset)
    assert any(locator_family(odd)[-1] == 0 for odd in reference)
    for odd, answers in reference.items():
        assert set(decode_five(tags, checks, odd, 0)) == set(answers)
    for size in range(5):
        odd, _ = probe(tags, checks, range(size), field)
        assert set(decode_five(tags, checks, odd, 0)) == set(reference.get(odd, []))
    print(
        "Subfield five-sets, readings, largest list",
        sum(map(len, reference.values())),
        len(reference),
        max(map(len, reference.values())),
    )


def ties(field):
    """Explicit 5/5 and 4/5 ties in the full field, with zero and unequal checks."""
    x = fq_default_poly_ctx(field).gen()
    left = tuple(sorted(word(r) for r, _ in (x**5 + 1).roots()))
    right = tuple(sorted(word(r) for r, _ in (x**5 + x + 1).roots()))
    assert len(set(left + right)) == 10 and left[0] == 1
    tags = left + right
    checks = [0] * 10
    odd, check = probe(tags, checks, range(5), field)
    assert probe(tags, checks, range(5, 10), field) == (odd, check)
    both = {tuple(range(5)), tuple(range(5, 10))}
    assert set(decode_five(tags, checks, odd, check)) == both
    checks[9] = 42
    assert decode_five(tags, checks, odd, 42) == [tuple(range(5, 10))]
    assert decode_five(tags, checks, odd, 1) == []
    shifted = [v ^ 1 for v in tags[1:]]
    zeros = [0] * 9
    odd, check = probe(shifted, zeros, range(4), field)
    assert probe(shifted, zeros, range(4, 9), field) == (odd, check)
    assert decode_five(shifted, zeros, odd, check) == [tuple(range(4, 9))]
    print("Five/five and four/five ties passed")


def benchmark(field):
    rng = np.random.default_rng(20261220)
    tags = np.arange(1, FIELD_SIZE, dtype=np.uint32)
    rng.shuffle(tags)
    tags.resize((SAMPLE_SIZE,))
    checks = rng.integers(CHECK_SIZE, size=SAMPLE_SIZE, dtype=np.uint16)
    subset = tuple(sorted(map(int, rng.choice(SAMPLE_SIZE, 5, replace=False))))
    odd, check = probe(tags, checks, subset, field)
    native()
    # Exercise the public entry point on a native-size prefix.
    small = (2, 247, 1023, 4094, 4095)
    sums, checksum = probe(tags, checks, small, field)
    assert decode_five(tags[:4096], checks[:4096], sums, checksum) == [small]
    start = process_time()
    answers, total = large_list(tags, checks, locator_family(odd), check)
    seconds = process_time() - start
    assert subset in answers
    all_sets = decode_five(tags, np.zeros_like(checks), odd, 0)
    assert len(set(all_sets)) == len(all_sets) == total
    kept = []
    for indices in all_sets:
        sums, checksum = probe(tags, checks, indices, field)
        assert sums == odd
        if checksum == check:
            kept.append(indices)
    assert set(answers) == set(kept)
    print(
        "Sample, before check, after check, CPU seconds",
        SAMPLE_SIZE,
        total,
        len(answers),
        round(seconds, 6),
    )
    print("Planted indices", subset)
    print("Odd sums and check", odd, check)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    field = checked_field()
    ties(field)
    exhaustive(field)
    benchmark(field)
