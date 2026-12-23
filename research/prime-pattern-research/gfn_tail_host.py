"""Test the degree-two and degree-four transform tails against exact polynomials."""

from ctypes import CDLL, POINTER, c_bool, c_uint32
from itertools import product
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
SEED = 20261221024
# Lazy fields and primitive roots of order 2^22 from quartet_lazy.cuh.
FIELDS = (
    (998244353, 267099868),
    (985661441, 79986183),
    (943718401, 754500478),
    (935329793, 86363943),
    (918552577, 86995699),
    (897581057, 523358721),
)


def build(folder):
    program = """
#include <stdint.h>
#include "gfn_tail.cuh"

extern "C" void run(uint32_t* x, uint32_t degree, uint32_t q,
                    uint32_t root, uint32_t quotient, bool negative) {
    if (degree == 2)
        gfn_tail::square<2>(x, q, root, quotient, negative);
    else
        gfn_tail::square<4>(x, q, root, quotient, negative);
}
"""
    path = Path(folder)/"tail.so"
    subprocess.run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                    "-shared", "-fPIC", "-I", str(HERE), "-x", "c++", "-", "-o", path],
                   input=program, text=True, check=True, timeout=15)
    run = CDLL(str(path)).run
    run.argtypes = [POINTER(c_uint32), c_uint32, c_uint32, c_uint32, c_uint32, c_bool]
    run.restype = None
    return run


def oracle(values, q, root, negative):
    """Square over the integers before reducing by X^degree - signed_root and q."""
    degree = len(values)
    coefficients = [0]*(2*degree)
    for i, a in enumerate(values):
        for j, b in enumerate(values):
            coefficients[i+j] += a*b
    signed_root = -root if negative else root
    scale = (degree//2)*pow(1 << 32, -1, q)
    return [(coefficients[i]+signed_root*coefficients[i+degree])*scale % q
            for i in range(degree)]


def matches(output, expected, q):
    return len(output) == len(expected) and all(
        0 <= value < 2*q and value % q == target for value, target in zip(output, expected))


def vectors(q, psi, degree, rng):
    edges = (0, 1, q//2, q-1, q, q+1, 2*q-1, 2*q, 2*q+1,
             (1 << 31)-1, 1 << 31, (1 << 31)+1, 3*q-1, 3*q, 3*q+1, 4*q-2, 4*q-1)
    for x in edges:
        yield (x,)*degree, psi
    # Each pair of coordinates visits all 17² boundary pairs because every
    # pair of these four linear forms is independent modulo 17.
    for i, j in product(range(17), repeat=2):
        values = (edges[i], edges[j], edges[(i+j) % 17], edges[(i+2*j) % 17])
        for root in (1, q-1, psi):
            yield values[:degree], root
    for i in range(256):
        values = tuple(rng.randrange(4*q) for _ in range(degree))
        root = rng.randrange(1, q) if i % 2 else pow(psi, rng.randrange(1, 1 << 22), q)
        yield values, root


def validate(run):
    rng = Random(SEED)
    controls = 0
    for degree in (2, 4):
        cases = 0
        for q, psi in FIELDS:
            assert pow(psi, 1 << 21, q) == q-1
            for values, root in vectors(q, psi, degree, rng):
                for negative in (False, True):
                    words = (c_uint32 * (degree+1))(*values, 0xFFFFFFFF)
                    run(words, degree, q, root, (root << 32)//q, negative)
                    expected = oracle(values, q, root, negative)
                    assert words[degree] == 0xFFFFFFFF
                    assert matches(words[:degree], expected, q), (
                        q, root, negative, values, words[:degree], expected)
                    cases += 1

            # X^(degree/2) squares to the signed root before scaling.
            basis = [0]*degree
            basis[degree//2] = 1
            expected = oracle(basis, q, psi, False)
            for damaged in (oracle(basis, q, psi, True), oracle(basis, q, psi+1, False),
                            [expected[0] ^ 1, *expected[1:]],
                            [expected[0]+2*q, *expected[1:]]):
                assert not matches(damaged, expected, q)
                controls += 1
        print("Degree", degree, "squares", cases, "coefficients", degree*cases)
    print("Fields", len(FIELDS), "seed", SEED, "rejected changes", controls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with TemporaryDirectory() as folder:
        validate(build(folder))
