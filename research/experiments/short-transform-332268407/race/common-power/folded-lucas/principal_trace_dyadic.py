"""A dyadic certificate for fixed-seed Lucas traces, with a small default check."""

import argparse
import ctypes
from hashlib import sha256
import resource
from time import process_time

from flint import ctx, fmpz

from proth_eta_decode import LIB

LEVEL = 36
HEIGHT = 108_000_000
PRECISION = 2*HEIGHT + 64


def approximation(residue, precision):
    """Use FLINT's simplest fraction in [(r-1)/2^t, (r+1)/2^t]."""
    assert residue % 2 == 0 and 1 < residue < 1 << precision
    word = ctypes.c_ssize_t
    rational = word*2
    ptr = ctypes.POINTER(word)
    LIB.fmpq_simplest_between.argtypes = [ptr, ptr, ptr]
    LIB.fmpq_simplest_between.restype = None
    LIB.fmpq_set_str.argtypes = [ptr, ctypes.c_char_p, ctypes.c_int]
    LIB.fmpq_set_str.restype = ctypes.c_int
    lower, upper, result = rational(), rational(), rational()
    for value in (lower, upper, result):
        LIB.fmpq_init(value)
    try:
        denominator = format(1 << precision, 'x')
        for side, delta in ((lower, -1), (upper, 1)):
            value = format(residue+delta, 'x') + '/' + denominator
            if LIB.fmpq_set_str(side, value.encode(), 16):
                raise ValueError('dyadic endpoint')
            del value
        del denominator
        LIB.fmpq_simplest_between(result, lower, upper)
        text = LIB.fmpq_get_str(None, 16, result)
        if not text:
            raise MemoryError('export')
        try:
            num, _, den = ctypes.string_at(text).partition(b'/')
            return int(num, 16), int(den or b'1', 16)
        finally:
            LIB.flint_free(text)
    finally:
        for value in (lower, upper, result):
            LIB.fmpq_clear(value)


def certificate(level, height, precision):
    start = process_time()
    modulus = fmpz(1) << precision
    mask = modulus - 1
    r = fmpz(4)
    for _ in range(level):
        r = (r*r - 2) & mask
    setup = process_time()
    print("Step, low bits, setup CPU seconds", level, precision, round(setup-start, 4))
    p, q = approximation(int(r), precision)
    middle = process_time()
    a = r*q - (fmpz(p) << precision)
    b = fmpz(q)
    # The following checks suffice even if the approximant is nonoptimal.
    assert abs(a) <= b and b > 0 and (a-r*b) % modulus == 0
    assert ((abs(a)+b) << height) <= modulus
    common = a.gcd(b)
    assert (b // common) >= (fmpz(1) << height)
    print("Widths of a, b, gcd, primitive b", a.bit_length(), b.bit_length(),
          common.bit_length(), (b//common).bit_length())
    for label, value in (("r", r), ("a", a), ("b", b)):
        raw = int(value).to_bytes((value.bit_length()+8)//8, "little", signed=True)
        print(label, "SHA-256", sha256(raw).hexdigest())
    print("Approximation, verification with hashes, total CPU seconds",
          [round(v, 4) for v in (middle-setup, process_time()-middle, process_time()-start)])
    print("Peak resident size (bytes on macOS)", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return int(r)


def controls():
    for level, height, bits in ((6, 5, 32), (9, 7, 48), (12, 10, 56)):
        residue = certificate(level, height, bits)
        modulus = 1 << bits
        # Independent recurrence with Python integers and direct denominator search.
        x = 4
        for _ in range(level):
            x = (x*x-2) % modulus
        assert x == residue
        for b in range(1, 1 << height):
            a = (x*b) % modulus
            assert min(a, modulus-a) >= 1 << height
    print("All direct denominator checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--large", action="store_true", help="verify the 216-million-bit certificate")
    args = parser.parse_args()
    ctx.threads = 1
    if args.large:
        certificate(LEVEL, HEIGHT, PRECISION)
    else:
        controls()
