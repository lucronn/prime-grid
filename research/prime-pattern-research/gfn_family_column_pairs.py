"""Two-word column transpose, with a separate scalar additive control."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_five_sources import _replace


MODES = ("S", "A", "P", "L")
CASES = ("484", "below", "above")
TRANSFORM = "gfn_skipped_pair_transform.cuh"
DISPATCH = "gfn_skipped_dispatch.cuh"
UNIT = "gfn_family_column_link.cu"

PAIR = """struct alignas(8) Pair { S word[2]; };
static_assert(sizeof(Pair)==8);
"""

# Outer lane = (c, h, high three bits of t, low bit of t) in low-to-high order.
# Inner lane = (c, d, h). Its ith register receives t = i XOR mask(d).
OUTER = {
    "A": """const int base = (lane&31) | ((outer&240)<<1) | ((lane&16)<<8);
            const int mask = Inverse ? inverse_mask(digit) : forward_mask(digit);
            return (base ^ (mask<<5) ^ ((digit&1)<<4)) + 512*(digit>>1);""",
    "P": "return (outer&255) + 2048*(outer>>8) + 256*(digit>>1);",
    "L": "return lane + 512*(digit>>1);",
}
INNER = {
    "A": "return (lane&15) + ((lane^(lane>>4))&16) + ((lane&480)<<4) + 32*digit;",
    "P": "return (lane&15) + ((lane&480)<<3) + 16*t;",
    "L": "return (lane&15) + ((lane&256)>>4) + ((lane&224)<<4) + (t&14)*16 + (t&1)*256;",
}


def transfers(outer, store, mode):
    paired = mode in ("P", "L")
    vector = paired and outer
    formula = (OUTER if outer else INNER)[mode]
    lines = ["auto address = [&](int digit) {"]
    if not outer and paired:
        lines.append("    const int t = digit ^ (Inverse ? inverse_mask(second) : forward_mask(second));")
    lines.extend(["    "+formula, "};"])
    for i in range(0, 16, 2 if vector else 1):
        cell = f"scratch[address({i})]"
        if vector:
            if store:
                lines.append(f"{cell} = Pair{{{{y.r{i},y.r{i+1}}}}};")
            else:
                lines.extend([f"const Pair p{i} = {cell};",
                              f"y.r{i} = p{i}.word[0];", f"y.r{i+1} = p{i}.word[1];"])
        else:
            if paired:
                cell += ".word[(lane>>4)&1]"
            register = ("y" if outer else "x")+f".r{i}"
            lines.append(f"{cell} = {register};" if store else f"{register} = {cell};")
    return "\n            ".join(lines)


def transform(text, mode):
    """Keep the scalar direct K for byte comparison. Change just the resident call."""
    start = text.index("template<bool Before, bool Inverse, bool Held, class Roots>")
    end = text.index("\n}", start)+2
    phase = _replace(text[start:end], "void column_phase(", "void mapped_phase(")
    if mode != "A":
        phase = PAIR + _replace(phase, "S* scratch", "Pair* scratch")
    for outer in (False, True):
        stride = 256 if outer else 16
        for store in (False, True):
            name = "store" if store else "load"
            first = phase.index(f"const int {name} = column_slot<{stride}>")
            last = phase.index("\n", phase.index(f"slot<{stride}>(0,15)", first))
            assert phase[first:last].count("scratch[") == 16
            phase = phase[:first]+transfers(outer, store, mode)+phase[last:]
    assert "column_slot" not in phase
    return text[:end]+"\n\n"+phase+text[end:]


def dispatch(text, mode, namespace):
    staged = text.index("struct Staged {")
    trial = text[staged:].replace("column_phase", "mapped_phase")
    if mode != "A":
        pair = namespace+"::detail::Pair"
        trial = _replace(trial, "S column[8192];", pair+" column[4096];")
        trial = _replace(trial, "S* shared,", pair+"* shared,")
    return text[:staged]+trial


def host(folder, mode, *, layout_fn=transform):
    import gfn_family_column_host as replay
    from gfn_family_column_repeat import typed_copy

    replay.stage(folder)
    layout = folder/"resident.cuh"
    layout.write_text(layout_fn(typed_copy(layout.read_text()), mode))
    header = folder/"S.hpp"
    header.write_text(dispatch(header.read_text(), mode, "resident"))
    source = Path(replay.__file__).with_suffix(".cpp").read_text()
    source = _replace(source, "resident::detail::column_phase", "resident::detail::mapped_phase")
    if mode != "A":
        for signature in ("bool Before, bool Inverse", "bool Inverse"):
            source = _replace(source, f"template<{signature}, class Bank>",
                              f"template<{signature}, class Bank, class Scratch>")
        assert source.count("const Bank& bank, S* scratch") == 2
        source = source.replace("const Bank& bank, S* scratch", "const Bank& bank, Scratch* scratch")
        source = _replace(source, "column<Inverse>(damaged.data(), bank, scratch);",
                          "resident::detail::Pair pairs[4096];\n"
                          "            column<Inverse>(damaged.data(), bank, pairs);")
    (folder/"host.cpp").write_text(source)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I.", "host.cpp", "-o", "check"],
        cwd=folder, check=True, timeout=60)
    run(["./check"], cwd=folder, check=True, timeout=90)


def address(mode, outer, inverse, lane, i):
    """Independent word-space model, including the old XOR permutation."""
    c = lane % 16
    if outer:
        h, d = lane//16 % 2, i
        t = (lane//32 % 8)*2 + lane//256
    else:
        h, d = lane//256, lane//16 % 16
        t = i ^ (8*(d % 2) if inverse else 4*(d % 4))
    if mode == "S":
        raw = 4096*h + 256*d + 16*t + c
        return raw ^ (raw >> 4) ^ (h << 4)
    if mode == "A":
        digit = t ^ (8*(d % 2) if inverse else 4*(d % 4))
        return 4096*h + 512*(d//2) + 32*digit + 16*((h+d)%2) + c
    if mode == "P":
        return 4096*h + 512*(d//2) + 32*t + 2*c + d%2
    assert mode == "L"
    return 1024*(d//2) + 512*(t%2) + 64*(t//2) + 32*h + 2*c + d%2


def mapping():
    for mode in MODES:
        for inverse in (False, True):
            signatures = []
            for outer in (True, False):
                width = 2 if outer and mode in ("P", "L") else 1
                image = {}
                offsets = set()
                for i in range(0, 16, width):
                    column = []
                    for lane in range(512):
                        for k in range(width):
                            location = address(mode, outer, inverse, lane, i+k)
                            assert 0 <= location < 8192 and location not in image
                            assert location % width == k
                            if k:
                                assert location == column[-1]+1
                            column.append(location)
                            image[location] = address("S", outer, inverse, lane, i+k)
                    for j in range(0, len(column), 32):
                        assert len({x % 32 for x in column[j:j+32]}) == 32
                    offsets.add(tuple(x-column[0] for x in column))
                assert len(image) == len(set(image.values())) == 8192
                if outer:
                    expected = image
                else:
                    assert image == expected
                signatures.append(len(offsets))
            if mode in ("P", "L"):
                assert signatures == [1, 2 if inverse else 4]
                mismatches = Counter()
                for lane in range(512):
                    for i in range(16):
                        loc = address(mode, False, inverse, lane, i)
                        mask = (8*(lane//16 % 2) if inverse else 4*(lane//16 % 4))
                        wrong = address(mode, False, inverse, lane, i ^ mask)
                        mismatches["orientation"] += wrong != loc
                        mismatches["component"] += (loc ^ 1) != loc
                        mismatches["lane"] += address(mode, False, inverse, lane ^ 256, i) != loc
                assert mismatches == {"orientation": 4096 if inverse else 6144,
                                      "component": 8192, "lane": 8192}
                assert len({(address(mode, False, inverse, lane, 0)&~1)%32
                            for lane in range(32)}) == 16
            print(mode, "inverse" if inverse else "forward", "outer/inner bases", signatures)


def sources():
    from gfn_family_column_extrema import ORIGINAL, Trial, boundary_cases, headers, manifest, parity

    parent = Trial.payload()
    assert manifest(parent) == ORIGINAL
    plans = [parity.plan(), *boundary_cases().values()]
    for case, plan in zip(CASES, plans, strict=True):
        files = {k: v for k, v in parent.items() if k.endswith((".inc", ".h", ".cuh")) or k == UNIT}
        files.update(headers(plan))
        for mode in MODES:
            data = files.copy()
            if mode != "S":
                data[TRANSFORM] = transform(files[TRANSFORM], mode)
                data[DISPATCH] = dispatch(files[DISPATCH], mode, "folded_transform")
            yield case, mode, plan, data


def stage(root, write):
    from gfn_family_column_extrema import compile_pair, setup

    digest = sha256()
    for case, mode, plan, data in sources():
        path = root/f"{case}_{mode}"
        if write:
            path.mkdir(parents=True)
        for name, body in sorted(data.items()):
            if write:
                (path/name).write_text(body)
            assert (path/name).read_bytes() == body.encode()
            digest.update(f"{path.name}/{name} {sha256(body.encode()).hexdigest()}\n".encode())
        if not write:
            continue
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            setup(folder, data)
            compiled = compile_pair(folder, plan)
        if mode == "S":
            reference = compiled
        for key in ("K1", "K3"):
            assert compiled[key] == reference[key]
        for key in ("S1", "S3"):
            flow, memory, sites = compiled[key]
            assert flow == reference[key][0]
            diff = Counter(dict(memory))
            diff.subtract(dict(reference[key][1]))
            diff = {op: n for op, n in diff.items() if n}
            assert all(".shared." in op for op in diff)
            if key == "S1":
                first = len(sites), diff
            else:
                assert (len(sites), diff) == first
        print(path.name, "resident PTX sites and memory delta", *first)
    print("Source digest", digest.hexdigest())
    assert digest.hexdigest() == "3c468640f7ddc5190ea939cab8fdd0fb406d2336405e7f3e4a47b3e5a2cc691a"


def build(root, toolkit, *, cases=None, modes=None):
    from gfn_direct_sass import command

    nvcc = str(toolkit/"bin/nvcc")
    assert "V13.0.88" in command(root, [nvcc, "--version"]).stdout
    assert command(root, ["g++-13", "-dumpfullversion"]).stdout.strip() == "13.3.0"
    if cases is None:
        cases = CASES
    if modes is None:
        modes = MODES
    for case in cases:
        for mode in modes:
            folder = root/f"{case}_{mode}"
            assert not (folder/"cuda_runtime.h").exists()
            result = command(folder, [nvcc, "-ccbin", "g++-13", "-std=c++17", "-O3", "-arch=sm_75",
                                      "-Xcompiler=-pthread", "-I.", "-Xptxas=-v", "--cubin",
                                      UNIT, "-o", "square.cubin"])
            (folder/"compiler.txt").write_text(result.stderr)
            for name, tool, flag in (("resource", "cuobjdump", "--dump-resource-usage"),
                                     ("assembly", "cuobjdump", "--dump-sass"),
                                     ("second", "nvdisasm", "--print-code")):
                output = command(folder, [str(toolkit/"bin"/tool), flag, "square.cubin"])
                (folder/(name+".txt")).write_text(output.stdout)
            print(folder.name, sha256((folder/"square.cubin").read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("mapping", "host", "stage", "build", "audit"))
    parser.add_argument("root", nargs="?", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "mapping":
        mapping()
    elif args.action == "host":
        for arm in MODES[1:]:
            with TemporaryDirectory() as tmp:
                print("UBSan", arm)
                host(Path(tmp), arm)
    elif args.action == "stage":
        stage(args.root, True)
    elif args.action == "build":
        build(args.root, args.toolkit)
    else:
        from gfn_family_column_pairs_audit import audit
        stage(args.root, False)
        audit(args.root)

