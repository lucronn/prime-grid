"""Two exact sets of low residue words for the screened Eisenstein grid."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx
from gmpy2 import mpz

from grid_eisenstein_bias import rows
from grid_eisenstein_slice import P, LAST, WIDTH

EXPONENT = (1 << 16)*3**7
RADIX = 1 << 64
MASK = RADIX-1
SPAN = mpz(3)**(LAST-P) << (2*WIDTH)
MODULUS = SPAN << 128
SECOND = SPAN*SPAN << 128
FILE = Path(__file__).with_suffix(".bin")
DIGEST = "903e689b1e8da719d478045d5012db6816150ac83cd0911e8f9eb0454153110f"
STREAM_DIGESTS = (
    "8347c771b10625289c824380b86d6d20478b1d0101eae25266af7fdec4cae86e",
    "8a1fd53c35d8a3d2c64bbd1dec2ee2cc358fe3e2f0b0d2c53680ffdafc1205ea",
)


def ends():
    """Bound the two small quotients and their distances to the next integer."""
    out = []
    for power in (1, 2):
        with ctx.workprec(602_652*power+192):
            scaled = arb(5)**(power*EXPONENT)*RADIX / arb(3)**(power*P)
            q = scaled.floor().unique_fmpz()
            assert q is not None and scaled-q < 1-2.0**-40
            out.append(mpz(int(q)))
    return out


def middle(first, last):
    """One initial exact division supplies the middle window for the square."""
    width = (MODULUS.bit_length()+7)//8
    if not FILE.exists():
        start = process_time()
        t = mpz(5)**EXPONENT
        base = mpz(3)**P
        assert (t << 64)//base == first
        print("Built T and first quotient, seconds", process_time()-start)
        second = (t << 32)**2 // base
        assert second//base == last
        window = second % MODULUS
        del second
        print("Exact middle division, cumulative CPU seconds", process_time()-start)
        with TemporaryDirectory(dir=FILE.parent) as folder:
            path = Path(folder)/FILE.name
            data = window.to_bytes(width, "little")
            assert sha256(data).hexdigest() == DIGEST
            path.write_bytes(data)
            FILE.hardlink_to(path)
    raw = FILE.read_bytes()
    assert len(raw) == width and sha256(raw).hexdigest() == DIGEST
    print("Middle window", len(raw), sha256(raw).hexdigest())
    return mpz.from_bytes(raw, "little")


def words(value, columns, stride):
    """Gather two consecutive words starting at bit stride*j."""
    length = stride*WIDTH + 128
    tail = value & ((mpz(1) << length)-1)
    data = np.frombuffer(tail.to_bytes(length//8+8, "little"), dtype="<u8")
    pos = stride*columns
    limb, shift = pos >> 6, pos & 63

    def part(index):
        return (data[index] >> shift) | (data[index+1] << (64-shift))

    return part(limb), part(limb+1)


def square_words(window, columns, correction, low_square, n, uncertainty=0):
    """Allow the true middle window to exceed this estimate by up to uncertainty."""
    fa, ha = words(window, columns, 2)
    fb, hb = correction
    fraction = fa-fb
    assert (fraction > 0).all() and (fraction < MASK-uncertainty).all()
    quotient = ha-hb-(fa < fb)
    return low_square - quotient*n


def replay(first, second, last):
    previous = P
    t = pow(5, EXPONENT, RADIX)
    low_square = np.uint64(t*t & MASK)
    # For T+K, the true middle floor rises by this integer plus 0, 1 or 2.
    with ctx.workprec(603_000):
        change = 2*RADIX**2 * arb(5)**EXPONENT / arb(3)**P
        lower = change.floor().unique_fmpz()
        assert lower is not None
        alternate = (second + mpz(int(lower))) % MODULUS
    digests = [sha256(), sha256()]
    count = 0
    samples = []
    half = np.uint64(1 << 63)
    for p, live in rows():
        divisor = mpz(3)**(p-previous)
        first //= divisor
        second //= divisor
        alternate //= divisor
        last //= divisor*divisor
        previous = p
        bits = np.frombuffer(live.to_bytes(WIDTH//8, "little"), dtype=np.uint8)
        columns = np.flatnonzero(np.unpackbits(bits, bitorder="little")).astype(np.uint64)+1
        n = (np.uint64(pow(3, p, RADIX)) << (columns*2)) + np.uint64(1)
        frac, high = words(first, columns, 2)
        # A first floor is stable, yet adding K to T changes every square
        # word. The second check keeps 2*frac away from multiples of K.
        assert (frac > 3).all() and (frac < MASK-3).all()
        assert ((frac < half-3) | (frac > half+3)).all()
        r1 = np.uint64(t) - high*n
        correction = words(last, columns, 4)
        r2 = square_words(second, columns, correction, low_square, n)
        shifted = square_words(alternate, columns, correction, low_square, n, 2)
        assert (r2 != shifted).all()
        if p == LAST:
            assert int(shifted[-1]) == 11459898530562472856
        for stream, values in zip(digests, (r1, r2)):
            stream.update(values.astype("<u8", copy=False).tobytes())
        if p in (P, LAST):
            for index in (0, -1):
                samples.append((p, int(columns[index]), int(r1[index]), int(r2[index])))
        count += len(columns)
    assert count == 12_564_754
    assert samples[0] == (P, 6, 13105251491499948967, 3842978225063737914)
    assert samples[-1] == (LAST, 16374, 9078902125811979223, 15056274319882285349)
    hashes = tuple(s.hexdigest() for s in digests)
    assert hashes == STREAM_DIGESTS
    print("Checks", count, hashes)
    print("Changed square words after adding 2^64", count)
    print("Edge samples", samples)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = process_time()
    first, last = ends()
    print("Quotient bit lengths", first.bit_length(), last.bit_length())
    second = middle(first, last)
    before = process_time()
    replay(first % MODULUS, second, last % SECOND)
    print("Decoding seconds and total CPU seconds", process_time()-before, process_time()-start)


if __name__ == "__main__":
    main()
