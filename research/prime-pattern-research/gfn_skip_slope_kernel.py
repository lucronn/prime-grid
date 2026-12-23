"""Compile the compact parity carry and check it against GMP and full-pitch arithmetic."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_skip_carry as full
import gfn_skip_ring as ring
from gfn_aligned_kernel import SHUFFLE as UP
from gfn_dither_columns_ptx import CARRY, kernel_bodies
from gfn_dither_device import initializer, row
from gfn_five_sources import _replace
from gfn_ring_arithmetic import SHUFFLE, check_exchange
from gfn_ring_banks import EXTRA, RUNTIME, STUB, WARP
from gfn_skip_slope import CASES, D, WEIGHTS, scale


def plan(d, shift):
    radix = (d << shift)**4
    source = full.plan(d, shift)
    cross = sum(WEIGHTS[k]*WEIGHTS[k+1] for k in range(0, 10, 2))
    weights = initializer([initializer([*WEIGHTS, 0]), f"{cross}LL"])
    with full.field_plans():
        for a in (1, 3):
            signed = full.envelope.SignedCarry(radix, a)
            high, low = map(list, zip(*signed.slope, strict=True))
            last = high[-1]
            high[-1] = 0
            before = [str(signed.reciprocal), f"{last}LL", row(high, 10), row(low)]
            source = _replace(source, ", ".join(before), f"{scale(radix, a)}u, {weights}")
    return source


def converter():
    carry = full.carry
    source = carry.signed_source((carry.ROOT/carry.KERNEL).read_text(), True)
    source = _replace(source, """    S reciprocal;
    I high_slope;
    Row slope_hi, slope_lo, frac_hi, frac_lo, matrix[fields];""",
                      """    U scale;
    Row slope_hi, frac_hi, frac_lo, matrix[fields];""")
    source = _replace(source, "    I hi, lo;", "    S hi;")
    source = _replace(source, """// src contains c*(n/2)/R^5. Precombine the two low-word factors.
// Its canonical range and centered weight bound the result by 3q/4.""",
                      "// Recover a signed lift from c*(n/8)/R^5, with |src| at most q.")
    start = source.index("    const I top = dot<Paired,10>")
    stop = source.index("\n}", start)
    # The ten paired terms always fit. Damaged inputs can wrap at the singleton.
    source = source[:start]+f"""    const W pairs = W(dot<Paired,10>(x.t,p.slope_hi,x.common));
    const I top = I(pairs+W(I(x.t[10])*p.slope_hi.a[10]));
    const S estimate = S(top>>60);
    x.t[11] = -(estimate+S((U(estimate)^odd)&1u));
    if constexpr (Paired) x.common += I(x.t[10])*x.t[11];
    // D is divisible by 2^29. Only the low 32 bits of the rounded word travel.
    const U rounded = U((W(top)+(W(1)<<28))>>29);
    return {{S(rounded+U(x.t[11])*{D >> 29}u)}};"""+source[stop:]
    source = _replace(source, """    const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)
                      + (i ? prev.hi : -prev.hi)+(I(draw)<<14);
    const I low_part = dot<Paired>(x.t,p.frac_lo,x.common)+(i ? prev.lo : -prev.lo);""",
                      """    const I product = I(prev.hi)*I(p.scale);
    const I projection = (i ? product : -product)>>18;
    const I high_part = dot<Paired>(x.t,p.frac_hi,x.common)+projection+(I(draw)<<14);
    const I low_part = dot<Paired>(x.t,p.frac_lo,x.common);""")
    source = _replace(source, "    __shared__ I hi[threads], lo[threads];",
                      "    __shared__ S hi[threads];")
    source = _replace(source, "    lo[lane] = slope.lo;\n", "")
    source = _replace(source, "{hi[previous],lo[previous]}", "{hi[previous]}")
    return ring.indexed_carry(source)


def exchange(source):
    """Only the initial lane pairs and their 16 edge values need shared slope slots."""
    source = _replace(source, "I hi[entries], lo[entries];", "S hi[width+warps];")
    source = _replace(source, "sizeof(CarryStorage) == 32768", "sizeof(CarryStorage) == 24256")
    source = _replace(source, "    a.lo[p] = x.lo;\n", "")
    source = _replace(source, "a.hi[lane-1],a.lo[lane-1]", "a.hi[lane-1]")
    source = _replace(source, "save_slope(a,edge,s);", "save_slope(a,width+lane/2,s);")
    source = _replace(source, "int t, const uint8_t* parity, uint8_t* next) {",
                      "int t, const uint8_t* parity, uint8_t* next, S& edge_slope) {")
    source = _replace(source, """    save_slope(a,out,s);
    // All in-place reads by these 16 rows precede the final writes.
    __syncthreads();
    const Slope prev{a.hi[prior],a.lo[prior]};""",
                      """    // Lane 31 supplies the last edge and keeps the new one for the next tile.
    const S send = col == 31 ? edge_slope : s.hi;
    const Slope prev{__shfl_sync(0xffffffffu,send,(col+31)&31)};
    edge_slope = s.hi;""")
    source = _replace(source, "    const int id = blockIdx.x;",
                      "    const int id = blockIdx.x;\n    S edge_slope = 0;")
    source = _replace(source, "if (epoch == 1) initialize<A>(work,draws,a.carry,first_row,parity);",
                      """if (epoch == 1) {
                initialize<A>(work,draws,a.carry,first_row,parity);
                edge_slope = a.carry.hi[width+threadIdx.x/width];
            }""")
    return _replace(source, "draws,a.carry,first_row,t,parity,next);",
                    "draws,a.carry,first_row,t,parity,next,edge_slope);")


def sources(point):
    shift, d, _ = CASES[point]
    data = ring.sources("skipped_"+point)
    data[full.carry.KERNEL] = converter()
    data[full.carry.PLAN] = plan(d, shift)
    data[ring.HEADER] = exchange(data[ring.HEADER])
    return data


def stage(folder, data):
    for name, source in data.items():
        (folder/name).write_text(source)


def check_ptx(folder, point):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA+UP+SHUFFLE)
    (folder/"cooperative_groups.h").write_text(STUB)
    before = ring.sources("skipped_"+point)
    after = sources(point)
    lengths = {}
    for mode, data in (("wide", before), ("compact", after)):
        stage(folder, data)
        for name, _, ops in kernel_bodies(folder, CARRY):
            multiplier = next(a for a in (1, 3) if f"Li{a}E" in name)
            lengths[mode, multiplier] = sum(ops.values())
            assert ops["bar.sync"] == 2
            assert ops["ld.shared.b64"] == ops["st.shared.b64"] == (2 if mode == "wide" else 0)
        seen = set()
        unit = _replace(data["square.cu"], f'"{ring.HEADER}"', f"<{ring.HEADER}>")
        for name, _, ops in kernel_bodies(folder, unit):
            if not name.startswith("_ZN4ring8pipelineILi"):
                continue
            a = int(name.split("ILi")[1][0])
            seen.add(a)
            print(point, mode, a, "virtual instructions, block barriers, up and indexed shuffles",
                  sum(ops.values()), ops["bar.sync"], ops["shfl.sync.up.b32"],
                  ops["shfl.sync.idx.b32"])
            compact = mode == "compact"
            assert ops["bar.sync"] == 7-int(compact)
            assert ops["bar.warp.sync"] == ops["shfl.sync.up.b32"] == 1
            assert ops["shfl.sync.idx.b32"] == int(compact)
            if compact:
                assert ops["ld.shared.b64"] == ops["st.shared.b64"] == 0
        assert seen == {1, 3}
    for a in (1, 3):
        print(point, a, "standalone carry virtual counts, wide and compact",
              lengths["wide", a], lengths["compact", a])


def guard_source():
    source = full.extremes()
    source = _replace(source, "    return draws;", """    for (auto& u : draws) u = (u&65532u)|2u;
    return draws;""")
    source = _replace(source, """        const Z error = (numerator-z*denominator)<<19;
        assert(-denominator < error && error < (denominator<<19)+denominator);""",
                      """        const Z error = (numerator-z*denominator)<<16;
        assert(-2*denominator < error && error < (denominator<<16)+2*denominator);""")
    source = _replace(source, "        assert(actual.parity[i] == mod(digit,2));",
                      """        assert(abs(digit) <= base);
        assert(actual.parity[i] == mod(digit,2));""")
    # Check the two summation orders even outside the signed lift guard.
    return _replace(source, "    assert(wrap.z[0] != wrong.z[0]);", """    assert(wrap.z[0] != wrong.z[0]);
    for (U& word : src.words) word = random_word();
    both<A>(src,draws);
    for (S packed : {INT32_MIN, INT32_MAX}) {
        const auto neg = quotient<true,A>(x,{packed},0,draws[0]);
        const auto pos = quotient<true,A>(x,{packed},1,draws[0]);
        assert(neg.z[0] != pos.z[0]);
    }""")


def host_check(folder, point, mode):
    shift, d, _ = CASES[point]
    stage(folder, sources(point))
    compiler = [*full.rounded.paired.COMPILER, "-I", folder]
    if mode == "guard":
        source = guard_source()
        compiler.extend([f"-DPACKED_D={d}UL", f"-DGFN_BASE_SHIFT={shift}",
                         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", "-lgmpxx", "-lgmp"])
    else:
        source = Path(ring.__file__).with_suffix(".cpp").read_text()
        source = _replace(source, "s.hi==t.hi && s.lo==t.lo", "s.hi==t.hi")
        source = _replace(source, "draws[i] = uint16_t(random());",
                          "draws[i] = uint16_t((random()&65532u)|2u);")
    program = folder/"check.cpp"
    program.write_text(source)
    binary = folder/"check"
    run([*compiler, program, "-o", binary], timeout=40, check=True)
    run([binary], check=True, timeout=60)
    print(point, mode, "passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable host assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("guard", "pitch", "ptx"))
    args = parser.parse_args()
    for mode in ([args.only] if args.only else ("guard", "pitch", "ptx")):
        if mode == "pitch":
            check_exchange()
        for point in CASES:
            with TemporaryDirectory() as tmp:
                if mode == "ptx":
                    check_ptx(Path(tmp), point)
                else:
                    host_check(Path(tmp), point, mode)
