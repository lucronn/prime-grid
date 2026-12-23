"""Sieve both directions in one high-resolution column of the Prime Grid parity table."""
from ctypes import c_int, c_uint64
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
import numpy as np

from grid_record_extension import D, LIMIT, P, S, WIDTH, cpu, survivors
from grid_record_horizon import library
from grid_record_minus import trace
from grid_record_neighbor import repeated, seed
from grid_record_pixels import LAST, small_primes, viewer_rows

A = 26_442_399
J = P + (S-1)//2
V = isqrt(2*A*A)
MASK = Path(__file__).with_suffix(".bits")
SHA = "eca7e60bf336f66768eb185f74ff517406159131bc34f9d8ff01564fcd28d1d7"


def check_grid():
    centers = survivors()
    assert np.isin([A, A+6, A+12], centers).all()
    for sign in (-1, 1):
        start = A+sign*D
        program = f"process.stdout.write(primeProgression({start+12},3,6).reverse());"
        assert list(viewer_rows(program)) == [1, 1, 1]
        y, x = divmod(LAST-start, WIDTH)
        print("viewer primes, lower x and y", [start+6*i for i in range(3)],
              WIDTH-1-x, WIDTH-1-y)


def bounds(a, p, s):
    # These conditions imply 32 a^2 2^p <= 2^s. The error in N / 2^(2j)
    # relative to the integer leading coefficient is strictly below 1.
    assert a > 0 and a%2 and p%2 and s%2
    assert p + (32*a*a-1).bit_length() <= s < 2*p
    limit = isqrt(2*a*a)
    j = p+(s-1)//2
    assert 2*a*a-limit*limit >= 1 and (limit+1)**2-2*a*a >= 1
    assert 4*a*a+2*(limit+1)+1 < 1 << min(63, p)
    assert 2*limit < 1 << min(63, (s-1)//2)
    return limit, j


def sizes():
    assert bounds(A, P, S) == (V, J)
    ctx.prec = 150
    # Bound the endpoint and central logs without materializing N.
    for c, digits in ((2*A*A-V*V, 100_000_008), (2*A*A, 100_000_016)):
        low = (2*J*arb(2).log()+arb(c-1).log())/arb(10).log()
        high = (2*J*arb(2).log()+arb(c+1).log())/arb(10).log()
        assert digits-1 < low < high < digits
        print("leading coefficient, digits", c, digits)


def sparse(a, p, s, v, q):
    j = p+(s-1)//2
    return ((2*a*a-v*v)*pow(2, 2*j, q) - a*a*pow(2, s+p+1, q)
            + a*a*pow(2, s, q) - v*pow(2, j+1, q) - 1) % q


def kernel(folder):
    run = library(folder).strip
    run.argtypes = [np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS"),
                    *([c_uint64]*6), np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1)]
    run.restype = c_int
    return run


def sieve(run, a, p, s, cutoffs, report=False):
    radius, j = bounds(a, p, s)
    flags = np.ones(2*radius+1, np.uint8)
    counts = np.zeros(3, np.uint64)
    previous = 2
    start = cpu()
    for limit in cutoffs:
        status = run(flags, radius, a, p, j, previous, limit, counts)
        if status:
            raise ArithmeticError(f"Strip sieve failed at stage {status}")
        previous = limit
        if report:
            print("cutoff, remaining, odd primes, split, single roots, CPU s",
                  limit, np.count_nonzero(flags), *counts.tolist(), round(cpu()-start, 3))
    return flags


def certificate(n, a, p, s, v, u):
    """One long doubling chain and four short trace ladders for in-range inputs."""
    j = p+(s-1)//2
    x = -repeated(u, s-1, n) % n
    previous = 0
    values = []
    for step, coefficient in ((0, a*a), (j-s+1, abs(v)), (p+1, a*a), (2*p-1, 2*a*a-v*v)):
        x = repeated(x, step-previous, n)
        previous = step
        values.append(trace(x, coefficient, n))
    left, right, third, fourth = values
    b = (left*left + right*right - 4) % n
    d = (third*third + fourth*fourth - 4) % n
    l = left*right % n
    m = third*fourth % n
    return ((b-d)**2 + (l-m)*((l*d-m*b) % n)) % n == 0


def controls(run):
    tested = primes = 0
    # Include both split and nonsplit divisors of a and divisors of 2^p-1.
    primes_to_check = tuple(small_primes(4096))
    trial = prod(primes_to_check)
    for p, s, a in ((15, 29, 9), (19, 37, 51), (23, 43, 119),
                    (27, 49, 279), (31, 53, 303), (33, 59, 511)):
        radius, j = bounds(a, p, s)
        flags = sieve(run, a, p, s, (17, 257, 4096))
        base = (a*((1 << p)-1))**2 << s
        assert all(base < (1+(v << j))**2 for v in (-radius-1, radius+1))
        for i, v in enumerate(range(-radius, radius+1)):
            n = fmpz(base-(1+(v << j))**2)
            assert n > 0 and n % trial == sparse(a, p, s, v, trial)
            assert (gcd(n, trial) == 1) == bool(flags[i])
            u = seed(n)
            ok = certificate(n, a, p, s, v, u)
            assert ok == (trace(u, (int(n)+1)//2, n) == n-2) == bool(n.is_prime())
            tested += 1
            primes += int(ok)
    print("direct trial masks, FLINT and Lucas checks, primes", tested, primes)


def seeds(flags):
    # By quadratic reciprocity the symbol can be read modulo d^2+4.
    # All d used here are below the trial cutoff, hence coprime to N.
    pending = np.flatnonzero(flags).astype(np.int32) - V
    for d in range(1, 200, 2):
        m = d*d+4
        good = np.array([fmpz(sparse(A, P, S, r, m)).jacobi(m) == -1 for r in range(m)])
        accepted = good[pending % m]
        if accepted.any():
            print("seed d, covered", d, int(accepted.sum()))
        pending = pending[~accepted]
        if not len(pending):
            return d
    raise ArithmeticError(f"Missing seeds for {len(pending)} candidates")


def load_mask():
    packed = np.fromfile(MASK, dtype=np.uint8)
    if sha256(packed).hexdigest() != SHA:
        raise ValueError("Unexpected strip mask")
    return np.unpackbits(packed, count=2*V+1, bitorder="little")


def report(flags):
    assert flags[V]
    forward, backward = flags[V+1:], flags[:V][::-1]
    print("negative, positive, both", np.count_nonzero(backward),
          np.count_nonzero(forward), np.count_nonzero(forward & backward))
    print("center +/- 25", "".join(map(str, flags[V-25:V+26])))
    assert seeds(flags) == 45
    packed = np.packbits(flags, bitorder="little")
    print("packed bytes, SHA256", packed.size, sha256(packed).hexdigest())
    assert sha256(packed).hexdigest() == SHA
    if "--export" in argv:
        MASK.write_bytes(packed.tobytes())
        assert np.array_equal(load_mask(), flags)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    check_grid()
    sizes()
    with TemporaryDirectory() as folder:
        run = kernel(folder)
        controls(run)
        if "--controls" not in argv:
            flags = sieve(run, A, P, S, (257, 1 << 20, 1 << 24, 1 << 28, LAST, LIMIT), True)
            report(flags)
