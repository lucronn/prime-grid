"""Stage and compile a matched two-module T4 comparison using only public prime-search inputs."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from functools import cache
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_CHILDREN, getrusage
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic


ENTRY = "gfn_family_column_link.cuh"
LINK = "gfn_family_column_link.cu"
UNIT = "square.cu"


def panels():
    from gfn_fourth_port import RADICES
    from gfn_discovery_rotated_schedule import RADIX

    return {"base": None, "public": RADIX, "split": RADIX,
            "low": min(RADICES), "high": max(RADICES)}


def port_data(radix, split):
    import gfn_fourth_port as port
    from gfn_fourth_split import specialize

    shared = port.variant(port.column.sources(), "shared_both")[port.rounded.LAYOUT]
    data = port.sources(radix, shared)
    return specialize(data) if split else data


@cache
def published():
    from gfn_family_packet_stream import SOURCE
    from gfn_family_ordinal_link import ORIGINAL, manifest

    data = {p.name: p.read_text() for p in SOURCE.iterdir() if p.suffix in {".cu", ".cuh", ".inc", ".h"}}
    assert manifest(data) == ORIGINAL
    return data


def linked(radix, split):
    """Match B's staged slot and host dispatch. Keep each radix's own plan and bank type."""
    from gfn_discovery_parity_launch import HEADER as segment_name, segment
    from gfn_family_column import HEADER, MAPPED_TABLE, TABLE, kernel, rounded, sources
    from gfn_five_sources import _replace

    data = port_data(radix, split)
    data[MAPPED_TABLE] = data[TABLE]
    data[TABLE] = sources()[TABLE]
    archive = published()
    for name in (TABLE, MAPPED_TABLE):
        assert archive[name] == data[name]
    handles = archive[ENTRY].replace("folded_transform", "pair_transform")
    handles = _replace(handles, "gfn_skipped_direct_ring.cuh", kernel.RING)
    data[ENTRY] = _replace(handles, "Kernel k1();\nKernel k3();\n", "")
    data[LINK] = f"""#define COLUMN_KERNELS
#include "{ENTRY}"
#include "{HEADER}"
namespace column_entry {{
Kernel s1() {{ return ring::pipeline<1>; }}
Kernel s3() {{ return ring::pipeline<3>; }}
}}
"""
    dispatch = data[HEADER]
    constants = dispatch[dispatch.index("namespace ring {"):dispatch.index("#if defined(__CUDACC__)")]
    data[kernel.KERNEL] = f'#pragma once\n#include "{ENTRY}"\n'+constants+"}\n"
    assert dispatch.count("dispatch_words[id]") == 2
    dispatch = dispatch.replace("dispatch_words[id]", "dispatch_words[1][id]")
    dispatch = dispatch.replace("dispatch_words[blocks]", "dispatch_words[2][blocks]")
    dispatch = _replace(dispatch, f'#include "{TABLE}"',
                        f'{{\n#include "{TABLE}"\n,\n#include "{MAPPED_TABLE}"\n}}')
    data[HEADER] = _replace(dispatch, "sizeof(dispatch_words)==24320", "sizeof(dispatch_words)==48640")
    header = data[rounded.LAYOUT]
    for marker in ("template<int From, int To>\nPAIR_INLINE void reorder", "inline void square("):
        header = _replace(header, "#if defined(__CUDACC__) || defined(__CUDA__)\n"+marker,
                          "#if !defined(COLUMN_KERNELS)\n"+marker)
    data[rounded.LAYOUT] = header
    body = segment()
    for factor in (1, 3):
        key = f"ring::pipeline<{factor}>"
        assert body.count(key) == 2
        body = body.replace(key, f"column_entry::s{factor}()")
    data[segment_name] = body
    data[UNIT] = f"""#include <{segment_name}>
void checked_interval(parity_segment::Buffers& data, const unsigned* factors) {{
    parity_segment::resources();
    parity_segment::advance(data, factors, 1584, true);
}}
int main() {{ return 0; }}
"""
    return data


def screen():
    from gfn_fourth_device import ROOT, HEADER, device_check

    with TemporaryDirectory() as tmp, redirect_stdout(None):
        folder = Path(tmp)
        device_check(folder)
        files = {UNIT: (folder/"device.cu").read_text()}
    for name in ("gfn_group_seeds.h", "gfn_inverse_gate.cuh", "gfn_progression.cuh", HEADER):
        files[name] = (ROOT/name).read_text()
    return files


def record(folder, bits):
    """Verify each generated host launcher on the identical public 1,048,576-step script."""
    import gfn_discovery_shift_launch as sdk
    from gfn_discovery_match_preflight import DECLARATIONS
    from gfn_discovery_mont_pair import FUNNEL
    from gfn_family_spacing_launch import recorder

    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        runtime = sdk.RUNTIME+sdk.WARP+sdk.EXTRA+sdk.SHUFFLE+sdk.HOST+DECLARATIONS+FUNNEL
        (work/"cuda_runtime.h").write_text(runtime)
        (work/"cooperative_groups.h").write_text(sdk.STUB)
        source = recorder((1584,)).replace("gfn_both_segment", "gfn_discovery_parity_segment")
        source = source.replace("both_segment", "parity_segment").replace("folded_transform", "pair_transform")
        source = source.replace("reuse_transform::detail::both", "kernels::middle")
        (work/"record.cu").write_text(source)
        flags = [sdk.CLANG, "-std=c++17", "-I.", "-I", folder, "-x", "cuda", "--cuda-gpu-arch=sm_75",
                 "-nocudainc", "-nocudalib", "--cuda-host-only", "-c"]
        for path in ("record.cu", folder/LINK):
            run([*flags, path], cwd=work, check=True, timeout=25)
        run(["clang++", "record.o", Path(LINK).stem+".o", "-o", "trace"], cwd=work, check=True, timeout=20)
        run([work/"trace"], cwd=work, input=bits, text=True, check=True, timeout=20)


def stage(root, write, launches=False):
    from gfn_family_spacing_launch import exponent, plan

    bits = exponent(plan().radix).digits(2)[1:]
    assert len(bits) == 1 << 20 and bits[28:1612].count("1") == 800 and bits[1612:3196].count("1") == 812
    for name, radix in {**panels(), "screen": None}.items():
        folder = root/name
        payload = screen() if name == "screen" else linked(radix, name=="split")
        digest = sha256()
        if write:
            folder.mkdir(parents=True)
        for key, content in sorted(payload.items()):
            if write:
                (folder/key).write_text(content)
            assert (folder/key).read_text() == content, key
            digest.update(key.encode()+b"\0"+sha256(content.encode()).digest())
        print(name, "source digest", digest.hexdigest())
        if name != "screen" and launches:
            record(folder, bits)


def build(root, toolkit):
    """Run on Linux ARM64 without a GPU. Each executable is only a linkage check."""
    nvcc = toolkit/"bin/nvcc"
    dump = toolkit/"bin/cuobjdump"
    second = toolkit/"bin/nvdisasm"
    for tool, version in [(nvcc, "V13.0.88"), (dump, "V13.0.85"), (second, "V13.0.85")]:
        assert version in run([tool, "--version"], check=True, text=True, capture_output=True).stdout
    assert run(["g++-13", "-dumpfullversion"], check=True, capture_output=True).stdout.strip() == b"13.3.0"
    start = monotonic()
    for folder in sorted(x for x in root.iterdir() if (x/UNIT).is_file()):
        print("Compiling", folder.name, flush=True)
        cmd = [nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75",
               "-Xcompiler=-pthread", "-I.", "-Xptxas=-v"]
        if folder.name == "screen":
            target = "square.cubin"
            cmd += ["--cubin", UNIT, "-o", target]
        else:
            target = "check"
            cmd += [UNIT, LINK, "-L", toolkit/"lib", "-ldl", "-o", target]
        result = run(cmd, cwd=folder, capture_output=True, text=True, timeout=90)
        (folder/"compiler.txt").write_text(result.stdout+result.stderr)
        if result.returncode:
            raise RuntimeError(result.stderr[-1800:])
        for name, flag in (("assembly", "--dump-sass"), ("resource", "--dump-resource-usage")):
            with (folder/(name+".txt")).open("w") as out:
                run([dump, flag, target], stdout=out, cwd=folder, timeout=20, check=True)
        if target == "check":
            run([dump, "--extract-elf", "all", target], cwd=folder, timeout=20, check=True, capture_output=True)
        with (folder/"second.txt").open("w") as out:
            for image in sorted(folder.glob("*.cubin")):
                if any(tag in image.read_bytes() for tag in (b".text._ZN14pair_transform",
                                                              b".text._ZN4ring", b".text._ZN6device",
                                                              b".text._ZN11square_wave")):
                    run([second, "--print-code", image.name], cwd=folder, stdout=out, check=True, timeout=20)
    usage = getrusage(RUSAGE_CHILDREN)
    print("CPU, wall and peak KiB", usage.ru_utime+usage.ru_stime, monotonic()-start, usage.ru_maxrss)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable compiler checks")
    cli = ArgumentParser()
    cli.add_argument("action", choices=("stage", "build", "record", "dense"))
    cli.add_argument("root", type=Path)
    cli.add_argument("--toolkit", type=Path)
    opt = cli.parse_args()
    root = opt.root.resolve()
    if opt.action == "build":
        build(root, opt.toolkit.resolve())
    elif opt.action == "dense":
        from gfn_fourth_port import dense, rounded
        # Check the published specialization before restoring the CPU
        # preprocessor guards. The two endpoint cubins use the shared path.
        public = panels()["public"]
        linked_split = linked(public, True)
        for name, content in linked_split.items():
            assert (root/"split"/name).read_text() == content, name
        for radix in (panels()["low"], public, panels()["high"]):
            with TemporaryDirectory() as tmp:
                data = port_data(radix, True)
                if radix == public:
                    guard = "#if !defined(COLUMN_KERNELS)"
                    assert linked_split[rounded.LAYOUT].replace(
                        guard, "#if defined(__CUDACC__) || defined(__CUDA__)"
                    ) == data[rounded.LAYOUT]
                dense(Path(tmp), radix, data)
    else:
        stage(root, opt.action=="stage", launches=opt.action=="record")
