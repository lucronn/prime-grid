"""Build the signed 256-row transform from the staged square and check it on a CPU."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_family_column import HEADER, TABLE, initializer, profiles, rounded, sources_for
from gfn_family_column_repeat import typed_copy
from gfn_five_sources import _replace
from gfn_discovery_middle_nine import NINE
from gfn_skip_layers import padded_host
import gfn_family_wider as geometry


MODES = ("S", "W", "W1")


OUTER = """
        const int r = outer_r(lane);
        const int c = outer_c(lane);
        const int b = (lane>>4)&1;
        const int h = 4*(index&1)+(r>>2);
        const int base = 1024*b+128*(index>>1)+8*(c&8);
        return {base+strip_slot(c,h),(r&3)^(2*b)};
"""


def layout(header):
    wide = Path(__file__).with_suffix(".cuh").read_text()
    start = NINE.index("\n", NINE.index("if constexpr (Stride==256) {"))
    end = NINE.index("    }", start)
    wide = _replace(wide, "// WIDE_NINE supplies the compact scalar_slot and vector_slot formulas.",
                    NINE[:start]+OUTER+NINE[end:])
    before = "inline void make_roots(Bank* bank, U q) {"
    header = _replace(typed_copy(header), before, """namespace wide {
inline void pack(Bank*, U, const std::vector<U>&);
}
inline void make_roots(Bank* bank, U q, bool wider=false) {""")
    end = header.index("\n}", header.index("inline void make_roots"))
    header = header[:end]+"    if (wider) wide::pack(bank,q,powers);"+header[end:]
    hook = "template<int Stride>\nPAIR_INLINE int column_slot("
    return _replace(header, hook, wide+"\n"+hook)


def reference():
    text = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    text = _replace(text, "namespace {", "namespace reference {")
    text = _replace(text, "void replay(", "void middle(")
    text = _replace(text, "    columns<false>(data,w);", "")
    return _replace(text, "    columns<true>(data,w);", "")


def stage(folder):
    files = sources_for("S")
    for name in (rounded.ARITHMETIC, "gfn_dither_ntt.h"):
        (folder/name).write_text(files[name])
    (folder/rounded.LAYOUT).write_text(layout(files[rounded.LAYOUT]))
    (folder/"reference.hpp").write_text(reference())


def replay(folder):
    stage(folder)
    source = Path(__file__).with_suffix(".cpp")
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         source, "-o", folder/"wide"], check=True, timeout=60)
    run([folder/"wide"], check=True, timeout=120)


def dispatch(text):
    start = text.index("    // The 11-bit physical")
    end = text.index("    return {work+offset,", start)
    text = text[:start]+"""    // Shift the field index by one and the strip parity by two.
    const U offset = ((word&0x00ffe000u)<<1) | ((word&8u)<<2);
"""+text[end:]
    begin = text.index("    using pair_transform::detail::column_phase;")
    end = text.index("\n}", begin)
    return text[:begin]+"""    pair_transform::detail::wide::column<true,Inverse>(
        job.address,job.address,job.bank,shared,lane);
    asm volatile("barrier.sync 1, 512;" ::: "memory");
    pair_transform::detail::wide::column<false,Inverse>(
        job.address,job.address,job.bank,shared,lane);"""+text[end:]


def device_sources(mode):
    data = sources_for("S")
    if mode == "S":
        data[rounded.LAYOUT] = typed_copy(data[rounded.LAYOUT])
        return data
    _, plan = geometry.plan()
    waves = geometry.table(plan)
    assert geometry.check(waves) == 114
    tags = [a+16*b for a, b in geometry.BANKS]
    data[TABLE] = initializer(initializer(row) for row in zip(*waves, tags, strict=True))
    data[HEADER] = dispatch(data[HEADER])
    text = layout(data[rounded.LAYOUT])
    first = text.index("template<int From, int To>\nPAIR_INLINE void reorder")
    last = text.index("#endif\n} // namespace detail", first)
    passes = Path(__file__).with_name("gfn_family_wide_device.cuh").read_text()
    text = text[:first]+passes+"\n"+text[last:]
    text = _replace(text, "detail::make_roots(table.data()+j,primes[j]);",
                   "detail::make_roots(table.data()+j,primes[j],true);")
    text = _replace(text, "detail::middle<<<dim3(512,fields),256>>>",
                    "detail::middle<<<dim3(256,fields),512>>>")
    if mode == "W1":
        text = _replace(text, "__launch_bounds__(512,2) middle", "__launch_bounds__(512,1) middle")
    data[rounded.LAYOUT] = text
    return data


def trials(root, write):
    digest = sha256()
    for mode in MODES:
        files = device_sources(mode)
        folder = root/mode
        if write:
            folder.mkdir(parents=True)
        for name, text in sorted(files.items()):
            if write:
                (folder/name).write_text(text)
            assert (folder/name).read_bytes() == text.encode()
            digest.update(f"{mode}/{name} {sha256(text.encode()).hexdigest()}\n".encode())
        if write and mode != "W1":
            with TemporaryDirectory() as tmp:
                kernels = profiles(Path(tmp),files)
            assert len(kernels) == 7
            for name, (body, ops) in kernels.items():
                if "pipeline" in name:
                    assert body.count("barrier.sync 1, 512;") == 2
                    assert ops["shfl.sync.bfly.b32"] == (16 if mode=="S" else 0)
                if "middle" in name:
                    assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
                    assert ops["shfl.sync.bfly.b32"] == (0 if mode=="S" else 16)
                print(mode,name.split("IL")[0],sum(ops.values()))
    print("Source digest",digest.hexdigest())
    assert digest.hexdigest() == "0c6d363386b4b7864ed2ed45f7880ec6af56ed430424311c0a986f53c2c21889"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable layout assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("host","stage","check"))
    parser.add_argument("root", nargs="?", type=Path)
    args = parser.parse_args()
    if args.mode == "host":
        with TemporaryDirectory() as directory:
            replay(Path(directory))
    elif args.root is None:
        parser.error("specify the trial directory")
    else:
        trials(args.root, args.mode=="stage")
