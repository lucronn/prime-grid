"""Audit the centered quadratic family at q=166096408 with Gaussian coordinates."""

from hashlib import sha256
from subprocess import run
from tempfile import TemporaryDirectory

from grid_scalar_double import compile_native

SIZE = 1 << 27


def replay():
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmidcentercheck")
        packed = run(["rtk", "proxy", exe], check=True, capture_output=True)
    print(packed.stderr.decode().strip())
    data = packed.stdout
    assert len(data) == SIZE // 8
    survivors = sum(byte.bit_count() for byte in data)
    position = next(i for i, byte in enumerate(data) if byte)
    byte = data[position]
    first = 8 * position + (byte & -byte).bit_length() - 1
    print("Survivors, first j and d", survivors, first, 27 + 50 * first)
    digest = sha256(data).hexdigest()
    print("SHA-256", digest)
    assert (survivors, first) == (15_190_681, 19)
    assert digest == "93b91051491f38e3438260dce0f356056a0c51db8e520a5553e8fc29aee35783"
    return survivors, first, digest


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    replay()
