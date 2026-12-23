"""Replay the staged 128-row shuffle and shared-memory functions on one CPU."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_family_local128_native import inputs


def stage(folder, mode):
    from gfn_skip_layers import padded_host

    fast = inputs(mode+"12")
    serial = inputs(mode+"16")
    assert fast.pop("square.cu").replace("true", "false") == serial.pop("square.cu")
    assert fast == serial
    # Expose the actual front and back templates. Host code supplies warp
    # shuffles, and drives the two halves of each shared exchange separately.
    name = "gfn_family_local128_device.cuh"
    device = fast[name]
    guard = device.index("#if defined(__CUDACC__)", device.index("void port("))
    front = device.index("template<int Order, bool Direct>", guard)
    kernel = device.index("__global__ void", front)
    tail = device.index("#undef LOCAL_STEP", kernel)
    fast[name] = device[:guard]+device[front:kernel]+device[tail:]
    # B propagates signs in its inner runs. The scalar layers outside those
    # runs use K in both cases, as in the staged B comparison.
    baseline = inputs("K12")["gfn_pair_transform.cuh"]
    fast["oracle_transform.cuh"] = baseline.replace("namespace pair_transform",
                                                    "namespace oracle_transform")
    for name, body in fast.items():
        (folder/name).write_text(body)

    # Keep the earlier host replay's scalar transform and logical ownership.
    source = Path(__file__).with_name("gfn_family_local128.cpp").read_text()
    roots = source[source.index("int offset("):source.index("using Roots =")]
    routes = source[source.index("struct Outer {"):source.index("void compare(")]
    host = padded_host(True, row=True)
    start = host.index("template<int Stride, bool Forward>")
    (folder/"mask.hpp").write_text(host[start:host.index("\n}", start)+2])
    (folder/"reference.hpp").write_text(roots+routes)


def replay(folder, mode):
    stage(folder, mode)
    binary = folder/"check"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True, timeout=60)
    print(mode+"12 / "+mode+"16", flush=True)
    run([binary], check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source assertions")
    for arithmetic in ("K", "B"):
        with TemporaryDirectory() as tmp:
            replay(Path(tmp), arithmetic)
