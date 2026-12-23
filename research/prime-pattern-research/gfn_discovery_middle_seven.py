"""Audit one fixed reciprocal and the named middle layers of the shifted GFN square."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_carry import FIXED
from gfn_aligned_octet_shift import octet, reduced_axes, vector
from gfn_direct_sass import fixed
from gfn_ring_alternative import middle_layout
import gfn_discovery_shift_slice as slice_code
from gfn_discovery_shift_slice import kernel, kernel_bodies, LAYOUT

R = 1 << 32


def fields():
    left, right = reduced_axes()
    qs = sorted(set(FIXED) | {q for _, group in left+right for q in group})
    assert (len(qs), qs[0], qs[-1]) == (121, 663224321, 1226309633)
    return qs


def folded(q, bound, p):
    """The correction is constant between successive odd multiples of R/p."""
    def quotient(x):
        return (p*x+R)//(2*R)

    points = [-bound, bound]
    for d in range(quotient(-bound)+1, quotient(bound)+1):
        start = ((2*d-1)*R+p-1)//p
        assert quotient(start-1)+1 == quotient(start) == d
        points.extend((start-1, start))
    return max(abs(x-q*quotient(x)) for x in points)


def single_jump(q, bound, cutoff):
    if bound < cutoff:
        return bound
    return max(cutoff-1, abs(cutoff-q), abs(bound-q))


def bounds(q, p, output=None, *, cutoff=None):
    strong = 5*q >= R
    pre = (12 if strong else 15)*q//8
    x = single_jump(q, pre, cutoff) if cutoff else folded(q, pre, p)
    z = (q*(R//2)+x*(q//2))//R
    total = max((k+1)*x*x+(7-k)*x*z for k in range(8))
    raw = (total+q*(R//2))//R
    if max(2*x, z, raw) >= R//2 or total >= 1 << 63:
        return None
    y = single_jump(q, raw, cutoff) if cutoff else folded(q, raw, output or p)
    join = raw+y
    if join >= R//2 or 8*join > (18 if strong else 21)*q:
        return None
    if p == 7:
        assert 7*max(pre, raw) < 3*R
    return x, z, total, raw, y, join, Fraction(join, q)


def census(qs):
    counts = []
    for p in [*range(4, 13), None]:
        rows = {q: bounds(q, p or (2*R+q//2)//q) for q in qs}
        counts.append(sum(v is None for v in rows.values()))
        if p == 7:
            assert not counts[-1]
            for tag, values in zip(("X", "Z", "partial", "raw", "Y", "join", "ratio"),
                                   zip(*rows.values(), strict=True), strict=True):
                peak, q = max(zip(values, qs, strict=True))
                print(tag, peak, float(peak) if tag == "ratio" else "", "at", q)
    print("Interval failures, p=4 through 12 and per-field", counts)
    assert counts == [121, 121, 108, 0, 15, 39, 49, 63, 81, 0]


def combinations(qs):
    success = []
    for p in range(4, 13):
        for u in range(4, 13):
            if all(bounds(q, p, u) for q in qs):
                success.append((p, u))
    assert success == [(7, 7), (7, 8)]
    for bits in range(4, 9):
        good = [a for a in range(1, 1 << (bits-2))
                if all(bounds(q, None, cutoff=a*(R>>bits)) for q in qs)]
        print("Threshold bits, working numerators", bits, good)
    nearest = [2*((R+q//2)//q) for q in qs]
    assert sum(bounds(q, p) is None for q, p in zip(qs, nearest, strict=True)) == 15
    assert all(bounds(q, 7, u) for q, u in zip(qs, nearest, strict=True))
    rows = {q: bounds(q, 7, 8) for q in qs}
    assert all(row[3]+(R>>3) < R//2 for row in rows.values())
    for index in (4, 5, 6):
        peak, at = max((row[index], q) for q, row in rows.items())
        print("Mixed bound, peak and field", index, peak, float(peak), at)


FORMS = {
    "high": "const S d = (oriented::high(x,7)+1)>>1;",
    "wide": "const S d = S((oriented::I(x)*7+(oriented::I(1)<<32))>>33);",
    "threshold": "const S d = S(x>613566756)-S(x< -613566756);",
    "offset": "const S d = U(x)+613566756u>1227133512u ? (x<0 ? -1 : 1) : 0;",
}


def rewrite(layout, form):
    if form == "original":
        return layout
    if form == "mixed":
        uniform = rewrite(layout, "high")
        expr = "if constexpr (Negative) return center7(z,q);"
        assert uniform.count(expr) == 1
        return uniform.replace(expr, """if constexpr (Negative) {
            const S d = (z+(1<<29))>>30;
            return S(U(z)-U(d)*U(q));
        }""")
    start = layout.index("template<bool Negative>\nPAIR_INLINE void square8")
    stop = layout.index("PAIR_INLINE void terminal(", start)
    helper = """PAIR_INLINE S center7(S x, S q) {
    %s
    return S(U(x)-U(d)*U(q));
}

""" % FORMS[form]
    body = layout[start:stop]
    assert body.count("oriented::center(") == 9
    return layout[:start]+helper+body.replace("oriented::center(", "center7(")+layout[stop:]


def variant(source, choice):
    if choice.startswith("row_"):
        source = middle_layout(source)
        choice = choice.removeprefix("row_")
    if choice.startswith("fixed_"):
        source = fixed(source, direct=False)
        choice = choice.removeprefix("fixed_")
    return rewrite(source, choice)


def sources(point, choice):
    data = slice_code.sources(point)
    data[LAYOUT] = variant(data[LAYOUT], choice)
    return data


def compile_panel(folder, point, *, mixed_only=False):
    data = slice_code.sources(point)
    for filename, body in data.items():
        (folder/filename).write_text(body)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    choices = () if mixed_only else (*FORMS, "fixed_original", "fixed_high")
    for choice in ("original", *choices, "fixed_mixed"):
        (folder/LAYOUT).write_text(variant(data[LAYOUT], choice))
        modules = {name: ops for name, _, ops in kernel_bodies(folder, "#include <square.cu>\n")}
        assert len(modules) == 7
        middle, = [ops for name, ops in modules.items() if "middle" in name]
        if choice == "original":
            prior = middle
            reference = modules
            assert sum(prior.values()) == 2340
        for name, ops in modules.items():
            if "middle" not in name:
                assert ops == reference[name]
        for op in prior.keys() | middle.keys():
            if op.startswith(("st.", "bar.", "ld.", "shfl.", "bra")):
                assert middle[op] == prior[op], (choice, op, middle[op], prior[op])
        print(point, choice, sum(middle.values()), "signed high", middle["mul.hi.s32"],
              "added", dict(middle-prior), "removed", dict(prior-middle))
        if choice in ("high", "fixed_high", "fixed_mixed"):
            assert sum(middle.values()) <= 2316
            extra = 16 if choice == "fixed_mixed" else 24
            assert middle["mul.hi.s32"] == prior["mul.hi.s32"]+extra


def dense_replay(folder, choice):
    """Keep a compact single field, preserving the actual pitch and tile permutations."""
    from gfn_aligned_octet_shift import HOST
    from gfn_five_sources import _replace

    data = sources("high", choice)
    for name in ("gfn_oriented.cuh", "gfn_dither_ntt.h"):
        (folder/name).write_text(data[name])
    (folder/LAYOUT).write_text(slice_code.host_layout(data[LAYOUT]))
    program = vector.host_source(octet.host_source())
    header = program[:program.index("// Use the same factored XOR")]
    transpose = vector.HOST.split("template<int From, int To>\nvoid verify_vector")[0]
    if choice == "row_fixed_mixed":
        transpose = _replace(transpose, "TileWord scratch[1024]", "TileWord scratch[1088]")
    edge = Path(slice_code.__file__).with_suffix(".cpp").read_text()
    columns = edge[edge.index("template<bool Before, bool Inverse, int InputPitch>"):
                   edge.index("template<bool Inverse>\nvoid edge_columns(")]
    middle = edge[edge.index("        for (int block=0; block<rows; ++block)"):
                  edge.index("\n    }\n}\n\nvoid tile(")]
    middle = _replace(middle, "(outer/width*fields+f)", "(outer/width)")
    for side in ("forward", "inverse"):
        address = "tr::tile_offset(i,tr::"+side+"_mask(row))"
        middle = _replace(middle, address, address+"/fields")
    middle = "\n".join(line[4:] for line in middle.replace("transform::", "").splitlines())
    wrapper = """
namespace tr = pair_transform::detail;
constexpr int threads=512, width=32, plane=16384, rows=512;
""" + columns + """
void replay(U* data, const Bank* bank) {
    const S q = bank->first[0].value;
    std::vector<U> work(size);
    for (int block=0; block<256; ++block)
        column_pair<false,4096>(work.data()+block/2*plane+block%2*16,data+16*block,bank);
""" + middle + """
    for (int block=0; block<256; ++block) {
        U* ptr = work.data()+block/2*plane+block%2*16;
        column_pair<true>(ptr,ptr,bank);
    }
    for (int i=0; i<size; ++i)
        data[i] = work[i%4096/32*plane+i/4096*32+i%32];
}
} // namespace
"""
    oracle = HOST[:HOST.index("    verify_vector")] + HOST[HOST.index("    std::vector<Bank>"):]
    oracle = _replace(oracle, "ACTIVE", "{663224321,850395137,1226309633}")
    oracle = _replace(oracle, "CHECK_SHIFT", "")
    src = folder/"dense.cpp"
    src.write_text(header + transpose + wrapper + oracle)
    compile_host(folder, src)
    run([folder/"audit"], check=True, timeout=45)


def compile_host(folder, src):
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, src,
         "-o", folder/"audit"], check=True, timeout=45)


def host(folder, qs):
    data = slice_code.sources("low")
    other = slice_code.sources("high")
    for name in (LAYOUT, "gfn_oriented.cuh", "gfn_dither_ntt.h"):
        if name == "gfn_oriented.cuh":
            def dynamic_part(body):
                return [line for line in body.splitlines() if "constexpr U primes[]" not in line]
            assert dynamic_part(data[name]) == dynamic_part(other[name])
        else:
            assert data[name] == other[name]
        (folder/name).write_text(data[name])

    source = data[LAYOUT]
    begin = source.index("template<bool Inverse, int Levels, int Base>\nPAIR_INLINE void run(")
    end = source.index("PAIR_INLINE int column_lane(", begin)
    control = source[begin:end].replace("void run(", "void old_run(")
    control = control.replace("PAIR_INLINE", "inline")
    control = control.replace("square8", "old_square8").replace("void terminal(", "void old_terminal(")
    trial = variant(source, "fixed_high")

    def terminal_body(body):
        return body[body.index("template<bool Negative>"):body.index("PAIR_INLINE int column_lane(")]

    assert terminal_body(trial) == terminal_body(rewrite(source, "high"))
    assert terminal_body(variant(source, "fixed_original")) == terminal_body(source)
    mixed = terminal_body(variant(source, "fixed_mixed"))
    mixed = mixed.replace("square8", "mixed_square8").replace("void terminal(", "void mixed_terminal(")
    control += mixed.replace("PAIR_INLINE", "inline")
    padded = variant(source, "row_fixed_mixed")
    assert terminal_body(padded) == terminal_body(variant(source, "fixed_mixed"))
    start = padded.index("struct alignas(16) TileWord")
    end = padded.index("\n}", padded.index("PAIR_INLINE void load_middle(", start))+2
    row = padded[start:end].replace("PAIR_INLINE", "inline")
    (folder/"padded.hpp").write_text("namespace pair_transform::padded {\n"+row+"\n}\n")
    (folder/LAYOUT).write_text(slice_code.host_layout(trial))
    (folder/"reference.hpp").write_text("namespace pair_transform::detail {\n"+control+"\n}\n")

    # Use the normal register shuffles and the actual tiled column code for the sparse trace.
    replay = vector.host_source(octet.host_source())
    masks = replay[replay.index("template<int Stride, bool Forward>\nint mask("):]
    masks = masks[:masks.index("\n}")+2]
    reorder = vector.HOST.split("template<int From, int To>\nvoid verify_vector")[0]
    edge = Path(slice_code.__file__).with_suffix(".cpp").read_text()
    edge = edge[edge.index("template<bool Before, bool Inverse, int InputPitch>"):
                edge.index("template<bool Inverse>\nvoid edge_columns(")]
    (folder/"movement.hpp").write_text(masks+"\n"+reorder+"\n"+edge)
    compile_host(folder, Path(__file__).with_suffix(".cpp"))
    run([folder/"audit"], text=True, input="\n".join(map(str, qs))+"\n", check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic checks")
    parser = ArgumentParser()
    parser.add_argument("--ptx", action="store_true")
    parser.add_argument("--mixed-only", action="store_true")
    parser.add_argument("--dense", action="store_true")
    options = parser.parse_args()
    qs = fields()
    census(qs)
    combinations(qs)
    with TemporaryDirectory() as scratch:
        host(Path(scratch), qs)
    if options.dense:
        for placement in ("fixed_mixed", "row_fixed_mixed"):
            print("Full-length replay", placement)
            with TemporaryDirectory() as scratch:
                dense_replay(Path(scratch), placement)
    if options.ptx or options.mixed_only:
        for point in ("low", "high"):
            with TemporaryDirectory() as scratch:
                compile_panel(Path(scratch), point, mixed_only=options.mixed_only)
