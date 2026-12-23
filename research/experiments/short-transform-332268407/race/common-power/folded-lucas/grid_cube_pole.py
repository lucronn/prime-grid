"""A single normalized eigenvalue for the first shifted prime-grid parities."""
from ctypes import CDLL, c_int
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_igusa_witt import artin_hasse, bits, times, transfer
from grid_sphere_sections import TARGET, residues, transform
from proth_diffusion_character import reduced
from proth_diffusion_orbit_trace import negative_log_quarter

POLE = Path(__file__).with_suffix(".bits")
CLASSES = Path(__file__).with_name("grid_cube_classes.bits")


def artin(n):
    """Binary Artin-Hasse series through degree n-1."""
    modulus = 1 << (n-1).bit_length()
    series = 1
    mask = (1 << n)-1
    for k in range(1, n, 2):
        exponent = -int(fmpz(k).moebius_mu())*pow(k, -1, modulus) % modulus
        for i in bits(exponent):
            if k << i >= n:
                break
            series ^= (series << (k << i)) & mask
    return series


def factors(n, series):
    """Positive-delay Artin-Hasse factors after replacing t by t/W."""
    delays = []
    for d, gamma in reduced(n.bit_length()+1).items():
        for i in bits(gamma):
            delay = (1 << i)-d
            if 0 < delay < n:
                assert d <= delay
                delays.append((delay, d))
    for delay, d in sorted(delays):
        yield [(k*delay, k*d) for k in bits(series & ((1 << ((n-1)//delay+1))-2))]


def blocks(n, series, limit):
    """Trade sparse shifted XORs for smaller working storage."""
    block = {(0, 0)}
    for f in factors(n, series):
        extended = block.copy()
        for delay, d in f:
            extended.symmetric_difference_update((r+delay, t+d) for r, t in block
                                                 if r+delay < n)
        if len(block) > 1 and len(extended) > limit:
            yield sorted(block-{(0, 0)})
            block = set(f) | {(0, 0)}
        else:
            block = extended
    if len(block) > 1:
        yield sorted(block-{(0, 0)})


def compile_native(folder):
    lib = Path(folder)/"pole.so"
    run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC", "-Wall", "-Wextra",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(lib)], check=True)
    native = CDLL(str(lib))
    vector = np.ctypeslib.ndpointer
    common = [c_int, c_int, vector(np.int32, 1), vector(np.int32, 2), vector(np.uint64, 1)]
    native.pole.argtypes = common + [vector(np.uint8, 1), vector(np.uint8, 1)]
    native.pole.restype = None
    native.adjoint.argtypes = common + [vector(np.uint8, 1)]
    native.adjoint.restype = None
    return native


def packed(array):
    return int.from_bytes(np.packbits(array, bitorder="little"), "little")


def principal(native, n, limit=1000, adjoint=False):
    series = artin(2*n+64)
    terms = []
    offsets = [0]
    for group in blocks(n, series, limit):
        terms.extend(group)
        offsets.append(len(terms))
    offsets = np.array(offsets, np.int32)
    coeff = np.array(terms, np.int32).reshape(-1, 2)
    art = np.frombuffer(series.to_bytes(8*(2+2*n//64), "little"), np.uint64)
    eigen = np.zeros(n, np.uint8)
    if adjoint:
        coeff[:, 1] += coeff[:, 0]
        native.adjoint(n, len(offsets)-1, offsets, coeff, art, eigen)
        return packed(eigen)
    linear = np.zeros(n, np.uint8)
    linear[0] = 1
    for delay, d in terms:
        if d == 1:
            linear[delay] ^= 1
    native.pole(n, len(offsets)-1, offsets, coeff, art, linear, eigen)
    assert eigen[0] == 1
    return packed(eigen)


def mul(a, b, length):
    if a.bit_count() < b.bit_count():
        a, b = b, a
    result = 0
    for j in bits(b):
        result ^= a << j
    return result & ((1 << length)-1)


def power(a, k, length):
    out = 1
    while k:
        if k & 1:
            out = mul(out, a, length)
        k //= 2
        if k:
            a = sum(1 << (2*i) for i in bits(a & ((1 << ((length+1)//2))-1)))
    return out


def project(value, size, tau):
    """Split the character distribution into its even and odd exponents."""
    first = 0
    for i in bits(value):
        if i & 1:
            first |= 1 << (i-1)
    even = value ^ mul(1 ^ tau, first, size)
    assert all(i % 2 == 0 for i in bits(even))
    return sum(1 << (i//2) for i in bits(even))


def distribution(poly, size):
    """Invert the Artin-Hasse character basis by parity sections."""
    series = artin(size)
    tau = sum(1 << (1 << i) for i in range(size.bit_length()-1))
    values = np.zeros(size, np.uint8)

    def walk(value, bound, start, step):
        if not value:
            return
        if bound == 1:
            values[start] = 1
            return
        mask = (1 << bound)-1
        even = project(value, bound, tau & mask)
        # Multiplication by E moves exponent 2a-1 to 2a.
        odd = project(mul(series & mask, value, bound), bound, tau & mask)
        walk(even, bound//2, start, 2*step)
        walk(odd, bound//2, (start-step) % size, 2*step)

    walk(poly, size, 0, 1)
    return values


def class_table(eigen, m, size):
    d = 2*m+1
    assert d >= size.bit_length()+1 and d*3 >= 2*size and d < 2*size
    precision = 2*size-d
    tau = sum(1 << (1 << i) for i in range(size.bit_length()))
    trace = power(eigen & ((1 << precision)-1), d, precision) << d
    t = project(trace, 2*size, tau)
    log_table = distribution(t, size)
    assert log_table[0] == ((mul(trace, tau, 2*size+1) >> (2*size)) & 1)
    labels = [negative_log_quarter(1+4*i, size.bit_length()-1) for i in range(size)]
    assert sorted(labels) == list(range(size))
    return log_table[labels]


def controls(native):
    assert artin(64) == artin_hasse()
    eigen = principal(native, 768)
    assert eigen == principal(native, 768, 24, adjoint=True)
    m, n = transfer(artin_hasse())
    b = times(m, n)
    step = b
    for d in range(1, 26):
        direct = 0
        for i, row in enumerate(step):
            direct ^= row[i]
        length = min(3*d, 64)
        assert direct & ((1 << length)-1) == power(eigen, d, length-d) << d
        if d == 25:
            break
        step = times(step, b)
    comparisons = 0
    for size in (16, 32, 64, 128, 256, 512):
        depths = sorted({(size+2)//3, size//2, size-1})
        for depth, exact in residues(size, depths):
            result = class_table(eigen, depth, size)
            assert np.array_equal(result, exact)
            comparisons += size
    print("Trace powers and classes checked", 25, comparisons)


def prize(native):
    size = 8192
    depth = TARGET % size
    width = size-depth
    assert (depth, width) == (3619, 4573)
    start = process_time()
    eigen = principal(native, 2*width-1)
    print("Normalized eigenvalue precision, CPU seconds", 2*width-1, round(process_time()-start, 3))
    assert eigen.to_bytes((2*width+6)//8, "little") == POLE.read_bytes()
    start = process_time()
    assert principal(native, 2*width-1, 650, adjoint=True) == eigen
    print("Adjoint CPU seconds", round(process_time()-start, 3))
    row = class_table(eigen, depth, size)
    moments = transform(row)
    assert np.flatnonzero(moments)[0] == depth
    old_depth = TARGET % 1024
    _, previous = next(residues(2048, [old_depth]))
    assert np.array_equal(transform(previous)[old_depth:old_depth+1024],
                          moments[depth:depth+1024])
    digest = sha256(np.packbits(row, bitorder="little")).hexdigest()
    assert np.packbits(row, bitorder="little").tobytes() == CLASSES.read_bytes()
    assert row[0] == 1 and int(row.sum()) == 4042
    assert int(row.sum()) << (TARGET >> 13).bit_count() == 2_069_504
    low, high = np.split(row, 2)
    assert np.bincount(2*low+high).tolist() == [1059, 972, 1060, 1005]
    _, halves = next(residues(1024, [old_depth]))
    assert np.array_equal(low ^ high, np.tile(halves, 4))
    print("First parity, odd classes, first 16 odd offsets", row[0], int(row.sum()),
          np.flatnonzero(row)[:16].tolist())
    print("Table digest", digest)
    return row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        engine = compile_native(folder)
        start = process_time()
        controls(engine)
        prize(engine)
        print("CPU seconds", round(process_time()-start, 3))
