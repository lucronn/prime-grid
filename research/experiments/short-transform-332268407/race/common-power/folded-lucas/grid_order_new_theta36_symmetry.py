"""Check one shared, weighted partner table against two prefixes and a sieve."""
from ctypes import CDLL, c_uint64
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory

from grid_order_new_theta36_circle import (
    LENGTH, U, compile_reader, element, independent, read, timed, unpack,
)


def compile_joint(folder):
    library = Path(folder)/"joint.so"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", "-Wall", "-Wextra",
         "-Werror", "-shared", "-fPIC", str(source), "-o", str(library)], check=True)
    joint = CDLL(str(library)).joint
    joint.argtypes = (c_uint64,)*5
    joint.restype = c_uint64
    return joint


def compare(kernel, joint, starts, step, width, repeats=1):
    assert 1 <= width <= LENGTH and 0 <= min(starts) <= max(starts) < step <= 2**21
    assert max(starts) + (width-1)*step < 2**54

    def fused():
        return element(joint(*starts, step, width, unpack(U**width)))

    def separate():
        return read(kernel, starts[0], step, width) + U**width*read(kernel, starts[1], step, width)

    control = [independent(kernel, start, step, width)[0] for start in starts]
    expected = control[0] + U**width*control[1]
    samples = {separate: [], fused: []}
    for trial in range(repeats):
        for method in ((separate, fused) if trial % 2 == 0 else (fused, separate)):
            result, ms = timed(method, repeats=1)
            assert result == expected
            samples[method].append(ms)
    if repeats > 1:
        before, after = median(samples[separate]), median(samples[fused])
        print("Labels, word, original ms, shared ms, ratio",
              2*width, hex(unpack(expected)), before, after, round(before/after, 3))
    return unpack(expected)


def main():
    rng = Random(2310)
    with TemporaryDirectory() as tmp:
        kernel = compile_reader(tmp)
        joint = compile_joint(tmp)
        for step in range(1, 65):
            for width in (1, 2, 8, 31):
                a = rng.randrange(step)
                for starts in ((0, step-1), (step-1, 0), (a, a), (a, rng.randrange(step))):
                    compare(kernel, joint, starts, step, width)
        print("Small direct checks", 64*4*4)
        q = 131_071
        starts = ((q-1)//2+3*q, (q-1)//2+4*q)
        for width in (1 << 16, 1 << 20, LENGTH):
            value = compare(kernel, joint, starts, 7*q, width, repeats=7)
        assert value == 0x1976583454A55


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
