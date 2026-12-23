"""Check the original 62-row extension with a different factor partition."""
import ctypes
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
from gmpy2 import mpz
import numpy as np

from grid_radial_chi8_screen import saved_mask
from grid_radial_common import scales
from grid_radial_common_density import N
from grid_radial_eisenstein import MASK_DIGEST
from grid_radial_screen import choose_rows
from grid_radial_walk import DRAW, HALF, saved_draw, saved_step
from grid_radial_walk_extend import DIGEST, PACKED

TABLE_HASH = "5e31c1d5777d00209d6215a569f6e11e7f82b6664111a451229b3452ca75ee13"


def walk_columns(modulus):
    """Replay each change of coordinate without the shared denominator formula."""
    assert sha256(DRAW.read_bytes()).hexdigest() == DIGEST
    q = saved_step()
    low = ((fmpz(1) << (N-1)) + q-1)//q
    length = 2*q*((255*low)//(2*q*HALF))
    initial, moves = saved_draw(length)
    inverse = pow(q, -1, HALF)
    residue = low % HALF
    offsets = [(c//2*inverse-residue) % HALF for c in choose_rows()]
    base = low % modulus
    multiplier = 2*(q % modulus)
    span = length % modulus
    coordinate = initial % modulus
    yield multiplier*(base+offsets[0]+HALF*coordinate) % modulus

    # Bound the fractional coordinate from below in units of 2^-128.
    # Each move adds w/v + t/(v*length). Its rounding loss is <2 units.
    unit = 1 << 128
    assert length > unit and 0 <= initial < length
    fraction = int((initial << 128)//length)
    for row, (v, t) in enumerate(moves, 1):
        w = -t*pow(int(length % v), -1, v) % v
        wrap, fraction = divmod(fraction + unit*w//v, unit)
        assert fraction + 1 + 2*row < unit
        change = (t+w*span)*pow(fmpz(v), -1, modulus)
        coordinate = (coordinate+change-wrap*span) % modulus
        yield multiplier*(base+offsets[row]+HALF*coordinate) % modulus


def records():
    limit = 1 << 20
    live = np.ones(limit + 1, dtype=bool)
    for p in range(2, isqrt(limit) + 1):
        if live[p]:
            live[p*p::p] = False
    live[:(1 << 18) + 1] = False
    primes = np.flatnonzero(live).tolist()
    assert len(primes) == 59_025
    # Reduce by blocks with GMP, independently of the primary remainder tree.
    blocks = [primes[i:i+256] for i in range(0, len(primes), 256)]
    products = [mpz(prod(block)) for block in blocks]
    modulus = fmpz(int(prod(products)))
    table = np.empty((len(primes), 63), dtype=np.uint32)
    table[:, 0] = primes
    for row, value in enumerate(walk_columns(modulus), 1):
        full = mpz(int(value))
        for i, (block, product) in enumerate(zip(blocks, products, strict=True)):
            part = full % product
            table[256*i:256*i+len(block), row] = [int(part % p) for p in block]
    assert row == 62 and sha256(table).hexdigest() == TABLE_HASH
    print("Independently reconstructed remainders, table SHA-256",
          len(primes)*row, sha256(table).hexdigest())
    assert np.all(table[:, 1:] < table[:, :1])
    return table


def verify():
    table = records()
    values = np.array(scales(), dtype="<u8")
    raw = PACKED.read_bytes()
    assert sha256(raw).hexdigest() == MASK_DIGEST
    before = np.frombuffer(raw, dtype="<u8")
    assert before.size == values.size and int(before.max()) < 1 << 62
    after = before.copy()
    with TemporaryDirectory() as directory:
        shared = Path(directory) / "verify.dylib"
        source = Path(__file__).with_suffix(".cpp")
        run(["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(source),
             "-o", str(shared)], check=True)
        scan = ctypes.CDLL(str(shared)).scan
        vector = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
        matrix = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=2, flags="C_CONTIGUOUS")
        scan.argtypes = [matrix, ctypes.c_size_t, vector, ctypes.c_size_t, vector]
        scan.restype = ctypes.c_uint64
        start = process_time()
        hits = scan(table, len(table), values, len(values), after)
        print("Checked incidences before mask intersection, CPU seconds",
              hits, process_time()-start)
    assert np.all((after & before) == after)
    assert hits == 6_008_179 and np.array_equal(after, saved_mask())
    for rows, expected in ((55, 8_932_682), (62, 9_975_704)):
        bits = (1 << rows) - 1
        old = int(np.bitwise_count(before & bits).sum())
        left = int(np.bitwise_count(after & bits).sum())
        assert old == expected
        print("Rows, original, removed, surviving, SHA-256", rows, old, old-left, left,
              sha256(after & bits).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    verify()
