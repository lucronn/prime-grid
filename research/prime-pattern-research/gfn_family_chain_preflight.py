"""Offline sm_75 frontend and host replays for the three lane-local layouts."""

from argparse import ArgumentParser
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_match_preflight import DECLARATIONS
from gfn_discovery_match_t4 import manifest
from gfn_discovery_mont_pair import FUNNEL
import gfn_discovery_shift_launch as sdk
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_chain_paths import compare
import gfn_family_chain_build as chain
import gfn_family_chain_duplex as duplex
import gfn_family_chain_ports as ports
import gfn_family_join_balance as paired
from gfn_five_sources import _replace


def guarded(data):
    variant = data.copy()
    variant[paired.UNIT] = _replace(data[paired.UNIT],
        "result.beta = ((index>>14)&1)&(parity[half]^parity[half+8192]);",
        """result.beta = 0;
    if (index & 16384u) result.beta = parity[half]^parity[half+8192];""")
    print("Conditional source", manifest(variant))
    return variant


def host(data, folder, split=False):
    """Exercise the exact device step against the independent natural-order scan."""
    reference = data["proposal.cu"]
    original = reference[reference.index("namespace direct {"):reference.index("#undef DIRECT_STEP")]
    source = data[paired.UNIT]
    step = source[source.index("namespace chain_direct {"):source.index("#undef DIRECT_STEP")]
    test = Path(__file__).with_name("gfn_family_chain_host.cpp").read_text()
    test = _replace(test, "return (col%span)*fields*owners + 32*row + slot;",
                    """return (col%span/2*2+slot/16)*fields*owners + 32*row + 16*(col%2) + slot%16;""")
    if split:
        test = _replace(test, "U mapped(U i) {", """U mapped(U i) {
    const U lane = (i/128)%8;
    return (i%span)*fields*owners + (i/1024)*8 + 4*(lane%2) + lane/2;
}

U middle_image(U i) {""")
        test = _replace(test, "chain::work_index(i) == pos", "chain::work_index(i) == middle_image(i)")
    headers = "#include <cstdint>\n#include <cstdio>\n#include <cstdlib>\n#define DIRECT_STEP inline\n"
    cpp = folder/"carry.cpp"
    cpp.write_text(headers+original+step+test)
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", cpp, "-o", "carry"],
        cwd=folder, check=True, timeout=45)
    run([folder/"carry"], cwd=folder, check=True, timeout=45)


def summarize(name, body, ops):
    def count(*prefixes):
        return sum(value for op, value in ops.items() if op.startswith(prefixes))

    fetch = {key: value for key, value in sorted(ops.items()) if key.startswith(("ld.global", "st.global"))}
    print(name, sum(ops.values()), "integer", count("add.", "sub.", "mul.", "mad.", "bfe.", "bfi.",
          "and.", "or.", "xor.", "shl.", "shr.", "shf.", "neg.", "not."),
          "shuffles", count("shfl."), "barriers", count("bar.", "barrier."),
          "branches", count("bra"), "global", fetch)
    if "pipeline" in name:
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == int(name.startswith("ordinary"))
        assert ops["ld.const.b32"] == 2
        assert count("shfl.") == (23 if name.startswith("ordinary") else 16)
    elif "middle" in name:
        if name.startswith("ordinary"):
            assert ops["ld.global.b32"] == ops["st.global.b32"] == 16
        else:
            assert ops["ld.global.v4.b32"] == ops["st.global.v4.b32"] == 4


def compile_units(folder, data, label, units):
    bodies = {}
    for name, body in data.items():
        (folder/name).write_text(body)
    runtime = sdk.RUNTIME + sdk.WARP + sdk.EXTRA + sdk.SHUFFLE + sdk.HOST + DECLARATIONS + FUNNEL
    (folder/"cuda_runtime.h").write_text(runtime)
    (folder/"cooperative_groups.h").write_text(sdk.STUB)
    (folder/"sys").mkdir(exist_ok=True)
    (folder/"sys/random.h").write_text("#pragma once\n")
    flags = ["-isystem", "/opt/homebrew/include"]
    for unit in units:
        run([sdk.CLANG, "-std=c++17", "-I.", "-x", "cuda", "--cuda-gpu-arch=sm_75",
             "-nocudainc", "-nocudalib", "-fsyntax-only", *flags, unit],
            cwd=folder, check=True, timeout=60)
        kernels = list(kernel_bodies(folder, f"#include <{unit}>\n", *flags))
        assert len(kernels) == (36 if unit == paired.prior.UNIT else 2)
        for kernel, body, ops in kernels:
            if not kernel.startswith("_ZN8proposal"):
                continue
            match = re.search(r"pipelineILi([13])E", kernel)
            if match:
                name = "ordinary" if unit == "proposal.cu" else label
                role = name+" pipeline"+match[1]
            elif "6detail6middleE" in kernel and label == "chain":
                role = "ordinary middle"
            elif "6detail12chain_middleE" in kernel:
                role = label+" middle"
            elif "6detail10chain_moveE" in kernel:
                role = label+" move"
            else:
                continue
            assert role not in bodies
            bodies[role] = body
            summarize(role, body, ops)
    return bodies


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for source and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("host", "compile"))
    args = parser.parse_args()
    duplex.layout.verify()
    duplex.check_middle()
    base = chain.build(paired.Trial.payload())
    packed = duplex.build(base)
    split = ports.build(packed)
    conditional = guarded(packed)
    joint = guarded(split)
    main_unit = paired.prior.UNIT
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        if args.only != "compile":
            chain.host_check(base["proposal.cu"], folder)
            for name, data in (("paired", packed), ("split", split), ("conditional", conditional),
                               ("joint", joint)):
                print("Host", name)
                host(data, folder, name in ("split", "joint"))
        if args.only != "host":
            bodies = compile_units(folder, base, "chain", ["proposal.cu", paired.UNIT, main_unit])
            bodies.update(compile_units(folder, packed, "paired", [paired.UNIT, main_unit]))
            bodies.update(compile_units(folder, split, "split", [paired.UNIT, main_unit]))
            assert conditional["fourth.h"] == packed["fourth.h"]
            bodies.update(compile_units(folder, conditional, "conditional", [paired.UNIT]))
            assert joint["fourth.h"] == split["fourth.h"]
            bodies.update(compile_units(folder, joint, "joint", [paired.UNIT]))
            old = duplex.tables(base["proposal.cu"])[1]
            new = duplex.tables(base[paired.UNIT])[1]
            compare(bodies, old, new)


if __name__ == "__main__":
    main()
