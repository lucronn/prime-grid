"""Rebuild the 230 compact windows from the saved draw and screen their offsets."""
from ctypes import CDLL, c_uint32
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations, islice
from pathlib import Path
from struct import iter_unpack
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_radial_screen import choose_rows
from grid_radial_smooth import CUTOFF, EXTRA, HEIGHT, MAX_BITS, N, ROWS, WIDTH, offsets, wheel
from grid_radial_theta_spacing import minimum
from grid_radial_walk import DRAW, HALF, combine, saved_step
from grid_radial_walk_extend import DIGEST
from grid_strip_holdout import small_primes
from principal_factorial_screen import remainder_tree

COUNT = sum(ROWS)
MASK = Path(__file__).with_suffix(".mask")
MASK_HASH = "97ccb07b9183d3ee7df3b2ec1c5cf752c40328b72f8fc8e99e02cc3857a96d15"
TABLE_HASH = "3cc81c85f030685011eb70717bc8759b72b0498220725717d53b3961f287cb8a"


def recorded_moves(rows):
    """Read the unused row words as a stream of 64-bit proposals."""
    data = b"".join(int(c//2 % (1 << 93_600)).to_bytes(11_700, "big") for c in rows)
    words = (x for x, in iter_unpack(">Q", data[:len(data)//8*8]))
    for candidate in words:
        v = candidate | (1 << 63) | 1
        if fmpz(v).is_prime():
            t = next(t for t in words if t < v)
            yield v, t


def load():
    raw = DRAW.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    q = saved_step()
    bits = N + 24 - q.bit_length() - MAX_BITS
    span = fmpz(1) << bits
    # The old file ends with 61 pairs of big-endian unsigned words.
    original = fmpz(int.from_bytes(raw[:-61*16], "big"))
    rows = choose_rows()
    start = (original*HALF+rows[0]//2) % span
    fraction = int(start >> (bits-128))
    moves = []
    for index, (v, t) in enumerate(islice(recorded_moves(rows[1:]), COUNT-1), 1):
        w = -t*pow(pow(2, bits, v), -1, v) % v
        wrap, fraction = divmod(fraction+((w << 128)//v), 1 << 128)
        # The actual fraction is less than 1+2*index units above this floor.
        assert fraction+1+2*index < 1 << 128 and wrap in (0, 1)
        moves.append((v, t, w, wrap))
    assert len(moves) == COUNT-1
    return q, span, start, moves


def multiplier(span, start, moves, row):
    """Recover any full multiplier without forming the intermediate rows."""
    if not 0 <= row <= len(moves):
        raise ValueError("Row out of range")
    scale, high, low = 1, 0, 0
    for v, t, w, wrap in moves[:row]:
        high = high*v + (w-wrap*v)*scale
        low = low*v + t*scale
        scale *= v
    change, rem = divmod(high*span+low, scale)
    assert not rem
    k = span+start+change
    assert span <= k < 2*span
    return k


def distinct(span, start, moves):
    """Separate every pair of positions by a modular rational-approximation test."""
    modulus = (1 << 127)-1
    size = int(span % modulus)
    k = (size+int(start % modulus)) % modulus
    residues = []
    for v, t, w, wrap in moves:
        residues.append(k)
        k = (k+(t+w*size)*pow(v, -1, modulus)-wrap*size) % modulus
    residues.append(k)
    wheels = [wheel(i)[0] for i, rows in enumerate(ROWS) for _ in range(rows)]
    centers = [k*value % modulus for k, value in zip(residues, wheels, strict=True)]
    assert all(centers)
    inverses = [pow(c, -1, modulus) for c in centers]
    bound = min(minimum(centers[i]*inverses[j] % modulus, modulus, WIDTH)
                for i, j in combinations(range(COUNT), 2))
    assert bound == 3492082378939614363859468697 and bound > WIDTH
    print("Cross-row minimum positive remainder lower bound", bound)


def compile_scan(directory):
    binary = Path(directory)/"screen.dylib"
    run(["c++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC",
         str(Path(__file__).with_suffix(".cpp")), "-o", str(binary)], check=True)
    lib = CDLL(str(binary))
    def array(dtype, ndim=1):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS")
    word, scalar = array(np.uint32), c_uint32
    lib.project.argtypes = [word, word, word, array(np.uint64, 2), scalar, scalar, array(np.uint32, 2)]
    lib.project.restype = None
    lib.screen.argtypes = [word, word, word, array(np.uint32, 2), scalar, scalar, scalar,
                           word, scalar, array(np.uint8, 2)]
    lib.screen.restype = None
    return lib


def project(lib, primes, period, q, span, start, moves):
    small_q = q % period
    def reduce(value):
        return remainder_tree(primes, value % period).astype(np.uint32)
    table = np.empty((COUNT, len(primes)), dtype=np.uint32)
    table[0] = reduce(small_q*((span+start) % period))
    fresh = reduce(small_q*(span % period))
    before = process_time()
    lib.project(primes, reduce(small_q), fresh, np.array(moves, dtype=np.uint64),
                len(moves), len(primes), table)
    assert np.all(table < primes) and sha256(table).hexdigest() == TABLE_HASH
    print("Projected entries, CPU seconds after first row and stride, SHA-256",
          table.size, round(process_time()-before, 4), sha256(table).hexdigest())
    return table


def rules(primes, value):
    """Encode the one forbidden offset class per prime, including the b | W case."""
    values = primes.tolist()
    stride = primes.copy()
    coefficient = np.array([value % p for p in values], dtype=np.uint32)
    for j in np.flatnonzero(coefficient == 0):
        p = values[j]
        if p > EXTRA:
            assert value % (p*p)
            stride[j] = p*p
            coefficient[j] = value//p % p
    return coefficient, stride


def full_check(row, primes, period, q, span, start, moves, value, b, keep, table):
    """Verify one complete projection and sieve by the unscaled candidate formula."""
    k = multiplier(span, start, moves, row)
    qk = q*k
    assert np.array_equal(remainder_tree(primes, qk % period), table[row])
    good = np.ones(WIDTH+1, dtype=bool)
    center = value*qk
    squared = center % (value*value)
    direct = remainder_tree(primes, center % period)
    for p, residue in zip(primes.tolist(), direct.tolist(), strict=True):
        if residue:
            good[p-residue::p] = False
        elif p > EXTRA and value % p == 0:
            quotient = int(squared % (p*p))//p
            if quotient:
                good[p*(p-quotient)::p*p] = False
    assert np.array_equal(good[b], keep)
    for status in (True, False):
        offset = int(b[np.flatnonzero(keep == status)[-1]])
        n = 1+qk*(value//offset)
        assert offset*n == center+offset and n % 4 == 1 and n % q == 1
        assert N < n.bit_length() <= HEIGHT
        divisor = n.gcd(period)
        assert (divisor == 1) == status
        print("Full row, b, label bits, gcd", row, offset, n.bit_length(), divisor)


def scan(lib):
    q, span, start, moves = load()
    print("Step bits, coordinate bits", q.bit_length(), span.bit_length()-1)
    distinct(span, start, moves)
    primes = np.array(list(small_primes(CUTOFF))[1:], dtype=np.uint32)
    period = fmpz.primorial_ui(CUTOFF)//2
    assert period.bit_length() == 1_510_927
    table = project(lib, primes, period, q, span, start, moves)
    masks = []
    first, cpu = 0, 0
    for side, rows in enumerate(ROWS):
        value, powers = wheel(side)
        b, _ = offsets(powers)
        coefficient, stride = rules(primes, value)
        keep = np.empty((rows, len(b)), dtype=np.uint8)
        before = process_time()
        lib.screen(primes, coefficient, stride, table[first:first+rows], len(primes),
                   rows, WIDTH, b, len(b), keep)
        cpu += process_time()-before
        print("Wheel, raw labels and survivors", side, keep.size, int(keep.sum()))
        masks.append(keep.ravel())
        first += rows
    flags = np.concatenate(masks)
    raw = np.packbits(flags, bitorder="little").tobytes()
    assert len(flags) == 26_949_672 and int(flags.sum()) == 7_843_124
    assert sha256(raw).hexdigest() == MASK_HASH
    print("Screen CPU seconds, positions, survivors, SHA-256", round(cpu, 5), len(flags),
          int(flags.sum()), sha256(raw).hexdigest())
    for side, local in ((0, 0), (4, 8), (7, ROWS[-1]-1)):
        row = sum(ROWS[:side])+local
        value, powers = wheel(side)
        b, _ = offsets(powers)
        keep = masks[side].reshape(ROWS[side], -1)[local]
        full_check(row, primes, period, q, span, start, moves, value, b, keep, table)
    assert MASK.read_bytes() == raw


def independent():
    """Rebuild every projection and bit without the native project or screen code."""
    q, span, start, moves = load()
    # The shared-denominator implementation computes its own wrap corrections.
    walk = combine(span, fmpz(1), span, [0]*COUNT, start,
                   [(int(v), int(t)) for v, t, _, _ in moves])
    primes = np.array(list(small_primes(CUTOFF))[1:], dtype=np.int64)
    period = fmpz.primorial_ui(CUTOFF)//2
    twice = walk.coefficients(q, period)
    raw = MASK.read_bytes()
    assert sha256(raw).hexdigest() == MASK_HASH
    flags = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little")
    digest = sha256()
    row, checked, surviving = 0, 0, 0
    for side, rows in enumerate(ROWS):
        value, powers = wheel(side)
        b, _ = offsets(powers)
        all_primes = primes.tolist()
        coefficient = np.array([value % p for p in all_primes], dtype=np.int64)
        divisors = np.where((coefficient == 0) & (primes > EXTRA), primes, 1)
        for j in np.flatnonzero(divisors > 1):
            p = all_primes[j]
            coefficient[j] = value//p % p
        steps = (divisors*primes).tolist()
        for _ in range(rows):
            u = twice[row]
            residue = (u+(u % 2)*period)//2
            projected = remainder_tree(primes, residue)
            digest.update(projected.astype("<u4").tobytes())
            starts = ((-coefficient*projected % primes)*divisors).tolist()
            eligible = np.ones(WIDTH+1, dtype=bool)
            for first, step in zip(starts, steps, strict=True):
                if first:
                    eligible[first::step] = False
            result = eligible[b]
            assert np.array_equal(result, flags[checked:checked+len(result)])
            surviving += int(result.sum())
            checked += len(result)
            row += 1
    assert surviving == 7_843_124 and checked == len(flags) and digest.hexdigest() == TABLE_HASH
    print("Independent projections, mask bits, survivors and projection hash",
          row*len(primes), checked, surviving, digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    begin = process_time()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--independent", action="store_true", help="Run the second full sieve")
    if parser.parse_args().independent:
        independent()
    else:
        with TemporaryDirectory() as folder:
            scan(compile_scan(folder))
    print("Total CPU seconds", round(process_time()-begin, 3))
