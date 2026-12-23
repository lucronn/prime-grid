"""One GMP gcd on the Colab host, with fixed-width big-endian input."""
import ctypes as c
import ctypes.util
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
import time
import traceback


class Integer(c.Structure):
    _fields_ = [("allocated", c.c_int), ("size", c.c_int), ("limbs", c.c_void_p)]


def gcd(library, raw, p):
    acc, modulus, factor = Integer(), Integer(), Integer()
    a, n, f = map(c.byref, (acc, modulus, factor))
    for value in (a, n, f):
        library.__gmpz_init(value)
    try:
        library.__gmpz_import(a, c.c_size_t(len(raw)), 1, c.c_size_t(1), 1, c.c_size_t(0), raw)
        library.__gmpz_setbit(n, c.c_ulong(p))
        library.__gmpz_sub_ui(n, n, c.c_ulong(1))
        library.__gmpz_gcd(f, a, n)
        # Typical hits are under 200 bits. Preserve a large gcd in a file for recovery.
        count = c.c_size_t()
        buf = c.create_string_buffer((p+7)//8)
        library.__gmpz_export(buf, c.byref(count), 1, c.c_size_t(1), 1, c.c_size_t(0), f)
        return int.from_bytes(buf[:count.value], "big")
    finally:
        for value in (a, n, f):
            library.__gmpz_clear(value)


def controls():
    fallback = "/opt/homebrew/lib/libgmp.dylib" if sys.platform == "darwin" else "libgmp.so.10"
    lib = c.CDLL(ctypes.util.find_library("gmp") or fallback)
    for method in ("init", "setbit", "sub_ui", "import", "gcd", "clear"):
        getattr(lib, "__gmpz_" + method).restype = None
    lib.__gmpz_export.restype = c.c_void_p
    for p, a in ((11, 1), (11, 23), (11, 89*3), (11, 2047), (127, 1 << 117),
                 (211, 15193 * (2**160 + 1)), (521, 2**520 + 123)):
        if gcd(lib, a.to_bytes((p+7)//8, "big"), p) != math.gcd(a, 2**p-1):
            raise ValueError("GMP control failed")
    return lib


def compute():
    lib = controls()
    p = 340120457
    raw = Path("job/acc.bin").read_bytes()
    if len(raw) != (p+7)//8 or not 0 < int.from_bytes(raw, "big") < (1 << p) - 1:
        raise ValueError("invalid accumulator")
    start = time.monotonic()
    f = gcd(lib, raw, p)
    elapsed = time.monotonic() - start
    if f.bit_length() > 8192:
        Path("large-factor.bin").write_bytes(f.to_bytes((f.bit_length()+7)//8, "big"))
        raise ValueError("large gcd, recompute with saved accumulator")
    if f < 1 or (f > 1 and (pow(2,p,f) != 1 or int.from_bytes(raw, "big") % f)):
        raise ValueError("incorrect divisor")
    return dict(p=p, gcd=str(f), seconds=elapsed, acc=sha256(raw).hexdigest(),
                gmp=c.c_char_p.in_dll(lib, "__gmp_version").value.decode())


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        controls()
        print("GMP controls passed")
    else:
        try:
            result = compute()
        except Exception:
            result = {"error": traceback.format_exc()[-1200:]}
        Path("gcd.pending").write_text(json.dumps(result))
        Path("gcd.pending").replace("gcd.json")
