"""Intercept the full four-span host CUDA schedule without allocating device images."""

from itertools import islice
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_family_shared_backend import CLANG, ROOT, plan, stage
from gfn_family_shared_rows import SPAN, inputs


def check(folder):
    stage(folder, plan())
    with (folder/"cuda_runtime.h").open("a") as stream:
        stream.write("int cudaDeviceSynchronize();\n")
    source = ROOT/"gfn_family_shared_launch.cu"
    flags = [CLANG, "-std=c++17", "-O2", "-I", folder, "-I", ROOT, "-x", "cuda",
             "--cuda-gpu-arch=sm_75", "-nocudainc", "-nocudalib", source]
    run([*flags, "-fsyntax-only"], check=True, timeout=30)
    obj, binary = folder/"trace.o", folder/"trace"
    run([*flags, "--cuda-host-only", "-c", "-o", obj], check=True, timeout=30)
    run(["/usr/bin/clang++", obj, "-o", binary], check=True, timeout=30)
    fixtures = list(islice(inputs(), 3))
    assert [label for label, _ in fixtures] == ["public", "maximum", "zero"]
    stream = b"".join(x.to_bytes(SPAN//8, "big") for _, words in fixtures for x in words)
    run([binary], input=stream, check=True, timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable launch checks")
    with TemporaryDirectory() as tmp:
        check(Path(tmp))
