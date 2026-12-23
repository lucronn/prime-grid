"""Audit the quadratic family at q=166096406 using its two Cartesian coordinates."""

from hashlib import sha256
from subprocess import run
from tempfile import TemporaryDirectory

from grid_scalar_double import compile_native

SIZE = 1 << 27


def replay():
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmidninecheck")
        packed = run(["rtk", "proxy", exe], check=True, capture_output=True)
    print(packed.stderr.decode().strip())
    data = packed.stdout
    assert len(data) == SIZE // 8
    survivors = sum(byte.bit_count() for byte in data)
    position = next(i for i, byte in enumerate(data) if byte)
    byte = data[position]
    first = 8 * position + (byte & -byte).bit_length() - 1
    print("Survivors, first j and ell", survivors, first, 1 + 10 * first)
    digest = sha256(data).hexdigest()
    print("SHA-256", digest)
    assert (survivors, first) == (15_252_215, 3)
    assert digest == "0436d04605a331b718cf9b19e09c04ca849a3f9d6be33ed86c422e178ab111e6"
    return survivors, first, digest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay()
