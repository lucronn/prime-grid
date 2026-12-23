"""Generate and check tile-first global addresses at the octet slice edges."""

from itertools import islice
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_kernel import FiveField, KERNEL, PLAN, generate, plan_text, survivor_examples
from gfn_aligned_octet_shift import source
from gfn_aligned_octet_transform import EXTRA, RUNTIME, WARP, arithmetic, counts, rounded
from gfn_aligned_round import vector_transfer
from gfn_dither_columns_ptx import CARRY, kernels
from gfn_five_sources import _replace


COLUMN = """    constexpr int input_pitch = Inverse ? 32 : 4096;
    const int base = ((blockIdx.x/2)*fields+field)*16384+(blockIdx.x%2)*16+lane%16;
    const int outside = Inverse ? base+(outer/16)*32
                                : field*size+blockIdx.x*16+lane%16+(outer/16)*4096;
    const int inside = base+(lane/16)*32;"""
MIDDLE = """    const int permuted = outer_lane(lane);
    const int pos = ((permuted/32)*fields+field)*16384+physical*32+permuted%32;"""
FINAL = """    constexpr U span = 512*32;
    const U tile = (i>>5)&127;
    const U local = (i>>12)*32+(i&31);"""
ORIGINAL = """    const int base = field*size+blockIdx.x*16+lane%16;
    const int outside = base+(outer/16)*4096;
    const int inside = base+(lane/16)*4096;"""
GROUPED = """int tile_offset(int i, int mask) {
    constexpr int stride = 8*fields*16384;
    return ((i&12)^mask)*stride+(i&3)*stride;
}"""
SIGNED = """int tile_offset(int i, int mask) {
    constexpr int stride = 8*fields*16384;
    const int lower = (mask&4) ? -4*stride : 4*stride;
    const int upper = (mask&8) ? -8*stride : 8*stride;
    return mask*stride+(i&3)*stride+((i&4) ? lower : 0)+((i&8) ? upper : 0);
}"""


def tile_transform(original):
    code = _replace(original, ORIGINAL, COLUMN)
    for i in range(16):
        read = f"src[(Inverse ? inside : outside)+{i}*32*"
        write = f"dst[(Inverse ? outside : inside)+{i}*32*"
        code = _replace(code, read+"4096]", read+"input_pitch]")
        code = _replace(code, write+"4096]", write+"32]")
    code = _replace(code, "    const int pos = field*size+physical*4096+outer_lane(lane);", MIDDLE)
    for mask in ("forward", "inverse"):
        start = f"data[pos+(i^{mask}_mask(row))*"
        code = _replace(code, start+"256]", start+"(8*fields*16384)]")
    return code


def tile_exit(original):
    # The signed lift has no parity accesses or logical index dependencies.
    start = original.index("DITHER_STEP Slope lift(")
    lift = original[start:original.index("\n}", start)]
    assert "src[j*n+i]" in lift and "(void)parity" in lift and lift.count("[i]") == 0
    prefix = "    const Slope slope = lift<Paired,Multiplier>("
    return _replace(original, prefix+"src,parity,size,i,x);",
                    FINAL+"\n"+prefix+"src+tile*fields*span,parity,span,local,x);")


def grouped(transform, formula, *, field_major=False):
    marker = "__global__ void __launch_bounds__(256,3) middle("
    if field_major:
        formula = _replace(formula, "8*fields*16384", "256")
    stride = "256" if field_major else "(8*fields*16384)"
    code = _replace(transform, marker, "PAIR_INLINE "+formula+"\n\n"+marker)
    for direction in ("forward", "inverse"):
        mask = direction+"_mask(row)"
        code = _replace(code, f"data[pos+(i^{mask})*{stride}]",
                        f"data[pos+tile_offset(i,{mask})]")
    return code


def extract(code, name):
    start = code.index("int "+name+"(")
    return code[start:code.index("}", start)+1]


def address_test(folder, transform, carry, field):
    """Run the exact generated offsets beside independent logical permutations."""
    host = Path(__file__).with_suffix(".h").read_text()
    names = ("column_lane", "physical_row", "row_start", "outer_lane", "forward_mask", "inverse_mask")
    functions = [extract(transform, name) for name in names]
    functions.append(_replace(extract(field, "tile_offset"), "tile_offset", "field_offset"))
    if "int tile_offset(" in transform:
        functions.append(extract(transform, "tile_offset"))
    host = _replace(host, "INDEX_FUNCTIONS", "\n".join(functions))
    for name, body in (("COLUMN_ADDRESS", COLUMN), ("MIDDLE_ADDRESS", MIDDLE), ("EXIT_ADDRESS", FINAL)):
        assert body in (carry if name == "EXIT_ADDRESS" else transform)
        host = _replace(host, name, body)
    for marker, prefix in (("READ_ADDRESS", "S(src[(Inverse"), ("WRITE_ADDRESS", "dst[(Inverse")):
        lines = [line for line in transform.splitlines() if prefix in line]
        assert len(lines) == 16
        addresses = [line.split(prefix.split("[")[0]+"[")[1].split("]")[0] for line in lines]
        host = _replace(host, marker, ",\n".join(addresses))
    for direction in ("forward", "inverse"):
        key = next(line.strip().split("data[")[1].split("]")[0] for line in transform.splitlines()
                   if "data[pos+" in line and direction+"_mask(row)" in line)
        assert transform.count(key) == 1
        host = _replace(host, direction.upper()+"_ADDRESS", key)
    binary = folder/"offsets"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-x", "c++", "-", "-o", binary],
        input=host, text=True, timeout=20, check=True)
    run([binary], check=True, timeout=20)


def compare(folder, old, variants, carry, tiled):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    for group, denominator in islice(survivor_examples(), 2):
        plans = [FiveField(group, denominator, a) for a in (1, 3)]
        (folder/rounded.ARITHMETIC).write_text(arithmetic(plans[0].fields))
        (folder/PLAN).write_text("".join(plan_text(p, "forward") for p in plans))
        groups = []
        for transform, last in ((old, carry), (variants["plain"], tiled)):
            panel = counts(folder, transform)
            (folder/KERNEL).write_text(last)
            for name, ops in kernels(folder, CARRY):
                a = int(name.split("Li")[1][0])
                panel[f"carry{a}"] = ops
            assert set(panel) == {"forward", "middle", "inverse", "carry1", "carry3"}
            groups.append(panel)
        prior, trial = groups
        for choice in ("grouped", "signed", "field"):
            updated = counts(folder, variants[choice])
            control = prior if choice == "field" else trial
            assert all(updated[k] == control[k] for k in ("inverse", "forward"))
            trial[choice] = updated["middle"]
            prior[choice] = prior["middle"]
        for name in prior:
            x, y = prior[name], trial[name]
            print(name, sum(x.values()), sum(y.values()), "added", dict(y-x), "removed", dict(x-y))
            for op in x.keys() | y.keys():
                if op.startswith(("ld.", "st.", "shfl.", "bar.")):
                    assert x[op] == y[op], op
        assert sum(trial["signed"].values()) == 2340


def study(folder):
    original = source(False)
    tiled = tile_transform(original)
    carry = vector_transfer(generate("forward"), True, source_count=6)
    final = tile_exit(carry)
    variants = {"plain": tiled, "grouped": grouped(tiled, GROUPED), "signed": grouped(tiled, SIGNED)}
    field = grouped(original, SIGNED, field_major=True)
    for variant in variants.values():
        address_test(folder, variant, final, field)
    variants["field"] = field
    compare(folder, original, variants, carry, final)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with TemporaryDirectory() as temp:
        study(Path(temp))
