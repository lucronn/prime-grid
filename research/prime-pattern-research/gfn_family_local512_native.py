"""Stage a paired square and the linked reference for an offline sm_75 audit."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

ARMS = ("outer", "fresh", "skew", "convert", "plain", "packed", "wide", "wide_packed", "B")


def fresh(data):
    """Form addresses at each use, using a warp identity from the eight-column trial."""
    from gfn_family_local512_exterior import HEADER
    from gfn_five_sources import _replace

    body = data[HEADER]
    lane = "int(__shfl_xor_sync(0xffffffffu,unsigned(threadIdx.x),0))"
    body = _replace(body, "const int tx = threadIdx.x, field", f"const int tx = {lane}, field")
    body = _replace(body, "first,draws,old,next,threadIdx.x);", f"first,draws,old,next,{lane});")
    return data | {HEADER: body}


def skew(data):
    """Pad the shared rows so that each outer stride is a constant displacement."""
    from gfn_family_local512_exterior import HEADER
    from gfn_five_sources import _replace

    body = _replace(data[HEADER], "group = 2*rows", "group = 1088")
    body = _replace(body, "group*(col/2)", "2*rows*(col/2)")
    body = _replace(body, "shared_bytes==59392", "shared_bytes==62208")
    body = _replace(
        body,
        "return 2*(row^(((row>>4)^(row>>8))&15))+(raw&1);",
        "return 2*(273*(row>>8)+17*((row>>4)&15)+(row&15))+(raw&1);",
    )
    phase = data["paired_phase.inc"]
    assert phase.count("^paired_exterior::transpose<256>(0,") == 64
    phase = phase.replace("^paired_exterior::transpose<256>(0,", "+paired_exterior::transpose<256>(0,")
    for port, direction in (("load", "forward"), ("store", "inverse")):
        mask = f"{direction}_mask(second)"
        phase = _replace(phase, f"transpose<16>(lane,{mask})", "transpose<16>(lane,0)")
        for i in range(16):
            phase = _replace(
                phase, f"{port}^paired_exterior::transpose<16>(0,{i})", f"{port}+2*({i}^{mask})"
            )
    return data | {HEADER: body, "paired_phase.inc": phase}


def vector(header):
    """Use explicit PTX for the two aligned transfers. Retain the host memcpy check."""
    from gfn_five_sources import _replace

    for instruction, marker in (
        (
            'asm volatile("ld.global.u64 %0, [%1];" : "=l"(pair) : "l"(ptr) : "memory");',
            "&pair,__builtin_assume_aligned",
        ),
        (
            'asm volatile("st.global.u64 [%0], %1;" :: "l"(ptr), "l"(pair) : "memory");',
            "__builtin_assume_aligned(reinterpret_cast<uint8_t*>",
        ),
    ):
        (line,) = [line for line in header.splitlines() if marker in line]
        header = _replace(
            header, line, f"#if defined(__CUDA_ARCH__)\n        {instruction}\n#else\n{line}\n#endif"
        )
    return header


def panels():
    from gfn_family_local512_exterior import conversion_inputs, inputs
    from gfn_family_local512_pair_middle import pack, paired, rounded, sources, variant
    from gfn_five_sources import _replace
    from gfn_fourth_link import linked

    outer = inputs()
    yield "outer", outer
    yield "fresh", fresh(outer)
    yield "skew", skew(outer)
    yield "convert", conversion_inputs()
    data = variant(sources(), "shared_both")
    reference = data[rounded.LAYOUT]
    for arm, header in (
        ("plain", paired(reference)),
        ("packed", paired(pack(reference))),
        ("B", reference),
    ):
        panel = {name: data[name] for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h")}
        if arm != "B":
            # NVCC 13.0.88 needs a byte pointer at this alignment intrinsic.
            header = _replace(
                header,
                "&pair,__builtin_assume_aligned(ptr,8)",
                "&pair,__builtin_assume_aligned(reinterpret_cast<const uint8_t*>(ptr),8)",
            )
            header = _replace(
                header,
                "__builtin_assume_aligned(ptr,8),&pair",
                "__builtin_assume_aligned(reinterpret_cast<uint8_t*>(ptr),8),&pair",
            )
        panel[rounded.LAYOUT] = header
        panel["square.cu"] = "#include <gfn_pair_transform.cuh>\n"
        yield arm, panel
        if arm != "B":
            yield "wide" if arm == "plain" else "wide_packed", panel | {rounded.LAYOUT: vector(header)}
    yield "linked/base", linked(None, False)


def manifest(root, write=False):
    digest = sha256()
    for arm, data in panels():
        folder = root / arm
        if write:
            folder.mkdir(parents=True)
        for name, source in sorted(data.items()):
            path = folder / name
            if write:
                path.write_text(source)
            content = path.read_bytes()
            assert content == source.encode(), path
            digest.update(f"{arm}/{name} {sha256(content).hexdigest()}\n".encode())
        assert {f.name for f in folder.iterdir() if f.suffix in {".h", ".cuh", ".cu", ".inc"}} == set(
            data
        )
    print("Source map", digest.hexdigest())


def build(root, toolkit):
    from gfn_family_local128_native import build as compile_kernels
    from gfn_fourth_link import build as compile_linked

    compile_kernels(root, toolkit, ARMS)
    compile_linked(root / "linked", toolkit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable source checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "verify", "build"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "build":
        build(args.root.resolve(), args.toolkit.resolve())
    else:
        manifest(args.root, write=args.action == "stage")
