"""Recover the 34-bit stage denominator from its canonical low bits alone."""

import argparse
import ctypes
from hashlib import sha256
from importlib import import_module
from math import gcd
import resource
import subprocess
import sys
from time import perf_counter, process_time

from flint import ctx, fmpz


HEIGHT = 15_768_580
INPUT_BYTES = (2*HEIGHT+7)//8
OUTPUT_BYTES = (HEIGHT+7)//8


def flint_library():
    """Use public FLINT symbols from the library already loaded by python-flint."""
    lib = ctypes.CDLL(import_module(fmpz.__module__).__file__)
    word = ctypes.POINTER(ctypes.c_ssize_t)
    for name in ("fmpz_init", "fmpz_clear", "fmpq_init", "fmpq_clear"):
        fn = getattr(lib, name)
        fn.argtypes = [word]
        fn.restype = None
    lib.fmpz_set_str.argtypes = [word, ctypes.c_char_p, ctypes.c_int]
    lib.fmpz_set_str.restype = ctypes.c_int
    lib.fmpq_reconstruct_fmpz.argtypes = [word, word, word]
    lib.fmpq_reconstruct_fmpz.restype = ctypes.c_int
    lib.fmpq_get_str.argtypes = [ctypes.c_void_p, ctypes.c_int, word]
    lib.fmpq_get_str.restype = ctypes.c_void_p
    lib.flint_free.argtypes = [ctypes.c_void_p]
    lib.flint_free.restype = None
    return lib


LIB = flint_library()


def symmetric(residue, modulus):
    """Reconstruct a signed fraction with FLINT's symmetric height bound."""
    # FLINT's fmpz occupies one machine word and fmpq holds two fmpz values.
    word = ctypes.c_ssize_t
    a, m, result = word(), word(), (word*2)()
    LIB.fmpz_init(a)
    LIB.fmpz_init(m)
    LIB.fmpq_init(result)
    try:
        if LIB.fmpz_set_str(a, format(residue, "x").encode(), 16):
            raise ArithmeticError("invalid residue")
        if LIB.fmpz_set_str(m, format(modulus, "x").encode(), 16):
            raise ArithmeticError("invalid modulus")
        if not LIB.fmpq_reconstruct_fmpz(result, a, m):
            raise ValueError("no rational within the symmetric height bound")
        text = LIB.fmpq_get_str(None, 16, result)
        if not text:
            raise MemoryError("rational export failed")
        try:
            numerator, _, denominator = ctypes.string_at(text).partition(b"/")
            return int(numerator, 16), int(denominator or b"1", 16)
        finally:
            LIB.flint_free(text)
    finally:
        LIB.fmpq_clear(result)
        LIB.fmpz_clear(m)
        LIB.fmpz_clear(a)


def decode(raw, height=HEIGHT):
    """Read C = 1+u/v mod 2^(2*height), with odd v and 0 <= u < v < 2^height."""
    if height <= 0 or len(raw) != (2*height+7)//8:
        raise ValueError("incorrect residue length")
    packed = int.from_bytes(raw, "little")
    modulus = 1 << (2*height)
    if packed >= modulus:
        raise ValueError("nonzero bits above the specified precision")
    x = packed-1
    # Center the unknown numerator in one lift, then undo the centering.
    signed, v = symmetric((2*x-1) % (2*modulus), 2*modulus)
    if not (0 < v < (1 << height) and v % 2 and signed % 2):
        raise ValueError("invalid reconstructed denominator or parity")
    u = (signed+v)//2
    if not (0 <= u < v and fmpz(x)*v % modulus == u):
        raise ValueError("reconstructed fraction fails the supplied residue")
    return u, v


def controls():
    count = 0
    for height in range(1, 8):
        limit = 1 << height
        modulus = limit**2
        for v in range(1, limit, 2):
            inv = pow(v, -1, modulus)
            for u in range(v):
                if gcd(u, v) != 1:
                    continue
                packed = (1+u*inv) % modulus
                raw = packed.to_bytes((2*height+7)//8, "little")
                assert decode(raw, height) == (u, v)
                count += 1
    print("Small reduced fractions", count, flush=True)


def stream():
    """Read only the residue on stdin. Emit fixed-width little-endian u then v."""
    raw = sys.stdin.buffer.read(INPUT_BYTES+1)
    cpu = process_time()
    start = perf_counter()
    u, v = decode(raw)
    elapsed = perf_counter()-start
    cost = process_time()-cpu
    output = u.to_bytes(OUTPUT_BYTES, "little") + v.to_bytes(OUTPUT_BYTES, "little")
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        peak *= 1024
    print("Decoder CPU seconds, elapsed seconds, peak bytes",
          round(cost, 4), round(elapsed, 4), peak, file=sys.stderr)
    sys.stdout.buffer.write(output)


def replay():
    # Only the parent process can see the replay data in memory.
    from proth_eta_band34 import PACKED_SHA, current_mask, projection, records, selected

    mask = current_mask()
    raw = projection(mask)
    assert len(raw) == INPUT_BYTES and sha256(raw).hexdigest() == PACKED_SHA
    output = subprocess.run([sys.executable, "-B", __file__, "--stream"],
                            input=raw, stdout=subprocess.PIPE, check=True).stdout
    assert len(output) == 2*OUTPUT_BYTES
    u = int.from_bytes(output[:OUTPUT_BYTES], "little")
    v = int.from_bytes(output[OUTPUT_BYTES:], "little")

    # Verify the recovered v independently by multiplying the eligible primes.
    levels = {}
    count = 0
    for t, p in records():
        if selected(mask, t):
            count += 1
            factor = fmpz(p)
            level = 0
            while level in levels:
                factor *= levels.pop(level)
                level += 1
            levels[level] = factor
    expected = fmpz(1)
    for factor in levels.values():
        expected *= factor
    assert count == 485_556 and expected == v
    assert fmpz(int.from_bytes(raw, "little")-1)*expected % (1 << (2*HEIGHT)) == u
    print("Recorded factors, recovered numerator and denominator bits",
          count, u.bit_length(), v.bit_length())
    print("Denominator SHA-256", sha256(output[OUTPUT_BYTES:]).hexdigest())


if __name__ == "__main__":
    ctx.threads = 1
    parser = argparse.ArgumentParser()
    parser.add_argument("--stream", action="store_true",
                        help="read the 34-bit stage residue on stdin and emit binary u,v")
    args = parser.parse_args()
    if args.stream:
        stream()
    else:
        controls()
        replay()
