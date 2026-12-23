"""Cooperative carry parity and offline sm_75 builds for the alternating GFN square."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_direct_sass as native


HEADER = "gfn_ring_kernel.cuh"
ARMS = ("control_one", "skipped_one", "control_four", "skipped_four")
FILES = ("gfn_pair_transform.cuh", "gfn_oriented.cuh", "gfn_dither_ntt.h",
         "gfn_dither_carry.cuh", "gfn_dither_plan.h", HEADER, "square.cu")


def indexed_carry(source):
    """Keep global parity addresses separate from the pitch of the field array."""
    from gfn_five_sources import _replace

    start = source.index("template<bool Paired, int Multiplier>\nDITHER_STEP Slope lift(")
    stop = source.index("// A row-specific interval", start)
    lift = source[start:stop]
    lift = _replace(lift, "Slope lift(", "Slope lift_at(")
    lift = _replace(lift, "U i, Lift& x)", "U i, Lift& x, U logical)")
    lift = _replace(lift, "(i&1) ? 0 : parity[i/2]^parity[i/2+n/2]",
                    "(logical&1) ? 0 : parity[logical/2]^parity[logical/2+size/2]")
    source = source[:start]+lift+source[start:]
    start = source.index("template<int Multiplier>\nDITHER_STEP void emit(")
    stop = source.index("#if defined(__CUDACC__)", start)
    emit = _replace(source[start:stop], "void emit(", "void emit_at(")
    emit = _replace(emit, "U n, U i)", "U n, U i, U offset)")
    emit = _replace(emit, "dst[j*n+i]", "dst[j*n+offset]")
    return source[:start]+emit+source[start:]


def parity_ring(source):
    from gfn_five_sources import _replace

    source = _replace(source, "    S words[fields][entries];",
                      "    S words[fields][entries];\n    U edge_parity[2*warps];")
    source = _replace(source, "sizeof(CarryStorage) == 32640", "sizeof(CarryStorage) == 32768")
    source = _replace(source, "CarryStorage& a, int first_row) {",
                      "CarryStorage& a, int first_row, const uint8_t* parity) {")
    source = _replace(source, "CarryStorage& a, int first_row, int t) {",
                      "CarryStorage& a, int first_row, int t, const uint8_t* parity, uint8_t* next) {")
    source = _replace(source, "(work,nullptr,length,index,x)", "(work,parity,length,index,x)")
    source = _replace(source, "            save_z(a,edge,z);",
                      "            save_z(a,edge,z);\n            a.edge_parity[edge-threads] = z.parity;")
    source = _replace(source, "lift<true,A>(held ? work : current,nullptr,",
                      "lift_at<true,A>(held ? work : current,parity,")
    source = _replace(source, "held ? index : local,x);", "held ? index : local,x,index);")
    source = _replace(source, """    save_z(a,out,z);
    __syncthreads();
    Quotient previous;""", """    save_z(a,out,z);
    if (col==31) a.edge_parity[edge-threads] = z.parity;
    __syncthreads();
    Quotient previous;
    const U prior_bit = __shfl_up_sync(0xffffffffu,z.parity,1);
    previous.parity = col ? prior_bit : a.edge_parity[prior-threads];""")
    source = _replace(source, "x,z,previous,current,plane,index,local",
                      "x,z,previous,current,next,plane,index,local")
    source = _replace(source, "const Bank* roots, const uint16_t* draws) {",
                      "const Bank* roots, const uint16_t* draws, const uint8_t* parity, uint8_t* next) {")
    source = _replace(source, "initialize<A>(work,draws,a.carry,first_row);",
                      "initialize<A>(work,draws,a.carry,first_row,parity);")
    return _replace(source, "draws,a.carry,first_row,t);", "draws,a.carry,first_row,t,parity,next);")


def sources(arm):
    import gfn_ring_t4 as ring
    import gfn_skip_carry as check
    import gfn_skip_layers as skip
    from gfn_ring_banks import UNIT

    mode, point = arm.split("_")
    shift, d, _ = skip.CASES[point]
    revised = mode == "skipped"
    assert revised or mode == "control"
    root = skip.rounded.ROOT
    transform = skip.layout() if revised else skip.fold.layout(skip.CONTROL)
    fields = skip.arithmetic(skip.FIELDS) if revised else skip.rounded.arithmetic()
    kernel = (root/HEADER).read_text()
    carry = check.carry
    original = carry.signed_source((root/carry.KERNEL).read_text(), revised)
    if revised:
        kernel = parity_ring(kernel)
        unit = UNIT.replace("const uint16_t*);", "const uint16_t*,const uint8_t*,uint8_t*);")
        assert unit.count("const uint8_t*,uint8_t*") == 2
        plan = check.plan(d, shift)
        converter = indexed_carry(original)
    else:
        unit = UNIT
        plan = check.control_plan(d, shift, omitted_scale=4)
        converter = ring.carry(original)
    return {skip.rounded.LAYOUT:ring.columns(transform), skip.rounded.ARITHMETIC:fields,
            "gfn_dither_ntt.h":(root/"gfn_dither_ntt.h").read_text(), carry.KERNEL:converter,
            carry.PLAN:plan, HEADER:kernel, "square.cu":unit.replace("<"+HEADER+">", '"'+HEADER+'"')}


def digest(root):
    manifest = []
    for arm in ARMS:
        for name in FILES:
            value = sha256((root/arm/name).read_bytes()).hexdigest()
            manifest.append(f"{arm}/{name} {value}\n")
    return sha256("".join(manifest).encode()).hexdigest()


def stage(root):
    for arm in ARMS:
        folder = root/arm
        folder.mkdir(parents=True)
        files = sources(arm)
        assert set(files) == set(FILES)
        for name, text in files.items():
            (folder/name).write_text(text)
    print("All 28 staged file hashes", digest(root))


def compare_sources(root):
    for arm in ARMS:
        for name, source in sources(arm).items():
            assert (root/arm/name).read_text() == source
    print("All 28 files reproduced", digest(root))


def host_check():
    """Use actual pitch-specific arithmetic and compare to the global reference."""
    from subprocess import run
    from gfn_skip_layers import rounded
    from gfn_grid_t4 import CASES

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for point in CASES:
            for name, source in sources("skipped_"+point).items():
                (folder/name).write_text(source)
            program = Path(__file__).with_suffix(".cpp")
            run([*rounded.paired.COMPILER, "-I", folder, program, "-o", folder/"check"],
                check=True, timeout=40)
            run([folder/"check"], check=True, timeout=40)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the signed ring checks")
    parser = ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    actions.add_parser("host")
    for label in ("stage", "check", "build"):
        cmd = actions.add_parser(label)
        cmd.add_argument("folder", type=Path)
        if label == "build":
            cmd.add_argument("toolkit", type=Path)
    args = parser.parse_args()
    if args.action == "stage":
        stage(args.folder)
    elif args.action == "build":
        print("Combined source map", digest(args.folder))
        native.build(args.folder, args.toolkit, ARMS)
    elif args.action == "check":
        compare_sources(args.folder)
    else:
        host_check()
