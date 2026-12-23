"""Generate and cross-check the 128-row public GFN square for sm_75."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

ARMS = ("K12", "K16", "B12", "B16", "outer")
EXTERIOR = """#include "gfn_family_local128_exterior.cuh"
template __global__ void local_exterior::pipeline<1>(
    unsigned*, const oriented::Root*, const uint16_t*, const uint8_t*, uint8_t*);
template __global__ void local_exterior::pipeline<3>(
    unsigned*, const oriented::Root*, const uint16_t*, const uint8_t*, uint8_t*);
template __global__ void local_exterior::columns<false>(
    unsigned*, const unsigned*, const oriented::Root*);
template __global__ void local_exterior::columns<true>(
    unsigned*, const unsigned*, const oriented::Root*);
template __global__ void local_exterior::convert<false,uint8_t>(uint8_t*, const uint8_t*);
template __global__ void local_exterior::convert<true,uint8_t>(uint8_t*, const uint8_t*);
template __global__ void local_exterior::convert<false,uint16_t>(uint16_t*, const uint16_t*);
"""


def inputs(arm):
    from gfn_discovery_middle_reuse import variant
    from gfn_discovery_parity_kernel import ROOT, kernel, rounded, sources
    from gfn_discovery_resident import payload
    from gfn_five_sources import _replace

    assert arm in ARMS
    reuse = arm.startswith("B")
    data = variant(sources(), "shared_both" if reuse else "skipped_negate")
    result = {name: data[name] for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h")}
    header = data[rounded.LAYOUT]
    # Omit only the obsolete GPU kernels and their launcher.
    for start, end in (("template<int From, int To>\nPAIR_INLINE void reorder",
                        "#endif\n} // namespace detail"),
                       ("inline void square(const U* input", "#endif\n} // namespace pair_transform")):
        at = header.index(start)
        header = header[:at] + header[header.index(end, at):]
    assert "__global__" not in header
    result[rounded.LAYOUT] = header
    if arm == "outer":
        name = "gfn_family_local128_exterior.cuh"
        result[name] = (ROOT/name).read_text()
        resident = payload(layout="four")
        result[kernel.CARRY] = resident[kernel.CARRY]
        result[kernel.PLAN] = resident[kernel.PLAN]
        result["square.cu"] = EXTERIOR
    else:
        name = "gfn_family_local128_device.cuh"
        source = (ROOT/name).read_text()
        if reuse:
            source = _replace(source, "const Bank* roots,", "const Bank* __restrict__ roots,")
        result[name] = source
        direct = "true" if arm.endswith("12") else "false"
        result["square.cu"] = f'#define LOCAL_DIRECT {direct}\n#include "{name}"\n'
    return result


def manifest(root, arms, *, write=False):
    digest = sha256()
    for arm in arms:
        folder = root/arm
        if write:
            folder.mkdir(parents=True)
        for name, source in sorted(inputs(arm).items()):
            path = folder/name
            if write:
                path.write_text(source)
            content = path.read_bytes()
            assert content == source.encode(), path
            digest.update(f"{arm}/{name} {sha256(content).hexdigest()}\n".encode())
    print("Source map", digest.hexdigest())


def virtual(arms):
    from gfn_discovery_mont_pair import FUNNEL
    from gfn_discovery_parity_kernel import kernel
    from gfn_dither_columns_ptx import kernel_bodies

    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        manifest(root, arms, write=True)
        for arm in arms:
            folder = root/arm
            runtime = kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE+FUNNEL
            (folder/"cuda_runtime.h").write_text(runtime)
            (folder/"cooperative_groups.h").write_text(kernel.STUB)
            kernels = list(kernel_bodies(folder, '#include "square.cu"\n'))
            assert len(kernels) == (7 if arm == "outer" else 1)
            for name, body, ops in kernels:
                assert ".local " not in body and "call.uni" not in body
                print(arm, name, ops.total(), "barriers", ops["bar.sync"],
                      "shuffles", ops["shfl.sync.bfly.b32"])


def build(root, toolkit, arms):
    from resource import getrusage, RUSAGE_CHILDREN
    from subprocess import run

    def command(folder, tool, *args):
        proc = run([toolkit/"bin"/tool, *args], capture_output=True, text=True,
                   cwd=folder, timeout=90)
        if proc.returncode:
            raise RuntimeError(proc.stderr[-4000:])
        return proc

    version = command(root, "nvcc", "--version").stdout
    assert "V13.0.88" in version
    print(version.splitlines()[-2])
    run(["g++-13", "-dumpfullversion"], check=True)
    for arm in arms:
        folder = root/arm
        assert not any((folder/header).exists() for header in ("cuda_runtime.h", "cooperative_groups.h"))
        print(arm, flush=True)
        result = command(folder, "nvcc", "-ccbin", "g++-13", "-std=c++17", "-O3", "-I.",
                         "-arch=sm_75", "-Xptxas=-v", "--cubin", "square.cu", "-o", "square.cubin")
        (folder/"compiler.txt").write_text(result.stderr)
        for name, tool, flag in (("resource", "cuobjdump", "--dump-resource-usage"),
                                 ("assembly", "cuobjdump", "--dump-sass"),
                                 ("second", "nvdisasm", "--print-code")):
            dump = command(folder, tool, flag, "square.cubin")
            (folder/f"{name}.txt").write_text(dump.stdout)
        print(*(line.strip() for line in result.stderr.splitlines()
                if "spill stores" in line or "registers" in line), sep="\n")
    print(getrusage(RUSAGE_CHILDREN))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "verify", "virtual", "build"))
    parser.add_argument("folder", type=Path, nargs="?")
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    parser.add_argument("--arms", nargs="+", choices=ARMS, default=ARMS)
    args = parser.parse_args()
    if args.action == "virtual":
        virtual(args.arms)
    elif not args.folder:
        parser.error("Supply the directory containing the five source trees")
    elif args.action == "build":
        build(args.folder, args.toolkit, args.arms)
    else:
        manifest(args.folder, args.arms, write=args.action == "stage")
