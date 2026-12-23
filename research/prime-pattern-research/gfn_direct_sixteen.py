"""Generate a direct 16-term terminal for the eleven-field prime-search square."""

from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_warp_floor as floor
from gfn_aligned_octet_transform import BANK, shorter
from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_ring_alternative import middle_layout
from gfn_warp_floor import EXTRA, RUNTIME, WARP, octet, quartet, rounded, vector


R = 1 << 32
K = R//4
MODES = ("center", "high", "wide")


def terms(k):
    for i in range(16):
        j = (k-i) % 16
        if i <= j:
            yield i, j, i+j >= 16


def bounds():
    """Prove signed dot, correction and inverse-entry ranges, including every fold bin."""
    rows = [list(terms(k)) for k in range(16)]
    assert sum(map(len, rows)) == 136
    for q in quartet.FIELDS:
        assert 7*q < 2*R and 7*q < 8*K and 16*K < 17*q
        raw = []
        for row in rows:
            count = wrapped = loose = 0
            for i, j, wrap in row:
                copies = 1 if i == j else 2
                count += copies
                if wrap:
                    assert j >= 8
                    wrapped += copies
                    loose += copies*(j < 13)
            assert count == 16 and loose <= 10
            limit = (4+F(wrapped*q, 8*R))*q*q
            assert limit < 1 << 63
            assert limit/R+1 < F(3*q, 2)
            assert (4+F(loose*q, 8*R))*q*q/R+F(q, 2) < R//2
            raw.append(limit/R+F(q, 2))
        assert max(raw[4:]) < R//2 and max(raw) < 2*q
        # The guarded high word lies in [-q,q] before subtracting adjust.
        assert q+(q+1)//2 < R//2
        # At depth 3 two U words give a signed sum and delta below 5q/4.
        # Lifting negative sums gives the V interval, even for two like siblings.
        for pad in (F(q, 8), F(q, 4)):
            peak = q+2*pad
            assert peak < R//2
            if pad == F(q, 8):
                assert q-peak == -F(q, 4) and peak == F(5*q, 4)
        for bucket in range(-3, 3):
            lo = max(bucket*K, -max(raw))
            hi = min((bucket+1)*K-1, max(raw))
            if hi < lo:
                continue
            pad = F(q, 8) if -2 <= bucket <= 1 else F(q, 4)
            assert -pad < lo-bucket*q <= hi-bucket*q < q+pad
    # The last fixture alternates the input sign, negating every row-3 product.
    q = quartet.FIELDS[0]
    for k, x, t, expected in ((0, 612343361, 869086091, 2159265866),
                              (3, 612351936, 1166653710, 2153310885),
                              (3, 612351936, 1166653710, -2153310885)):
        w = t-q
        z = x*w-q*((x*round(F(R*w,q))+R//2)//R)
        total = (k+1)*x*x+(15-k)*x*z
        if expected < 0:
            total = -total
        correction = (total*(2-q)+R//2) % R-R//2
        raw = (total-correction*q)//R
        assert raw == expected and abs(raw) > R//2
        assert ((raw+R//2) % R-R//2) % q != raw % q
        hi = total >> 32
        guarded = hi+(q if hi < 0 else -q)-((correction*q) >> 32)
        folded = guarded-(guarded >> 30)*q
        assert abs(guarded) < R//2 and -q < 8*folded < 9*q and (folded-raw) % q == 0
        print("Overflow control, guarded output", raw, folded)
    print("Signed bounds", len(rows)*len(quartet.FIELDS))


WEIGHTS = """
    for (int i=0; i<deep; ++i) {
        const W root = powers[deep+i];
        const Root term = oriented::encode(U(root*root%q),q);
        if (oriented::rounded_high(term.quotient,S(q))!=term.value)
            throw std::runtime_error("terminal weight did not round trip");
        bank->tail[i] = term.quotient;
    }
"""


def terminal(mode):
    """Assign a wrapped pair's single weight to its larger index."""
    assert mode in MODES
    code = [
        "PAIR_INLINE void terminal(S* v, S q, const Bank* table, int start) {",
        "    using oriented::I;",
        "    const Root root = load<deep>(table,start,q);",
    ]
    for i in range(16):
        code.append(f"    const S x{i} = oriented::center(v[{i}],q);")
    for j in range(8, 16):
        term = f"oriented::times(x{j},root,q)"
        if mode == "center" and j >= 13:
            term = f"oriented::center({term},q)"
        code.append(f"    const S z{j} = {term};")
    if mode != "center":
        code += [
            "    const auto guarded = [&](I total) {",
            "        const S hi = S(total>>32);",
            "        const S correction = S(U(total)*(2u-U(q)));",
            "        const S adjust = oriented::high(correction,q);",
        ]
        if mode == "high":
            code.append("        return fold(oriented::reduce(hi,q)-adjust,q);")
        else:
            code += [
                "        const I raw = I(hi)-adjust;",
                "        return S(U(raw)-U(raw>>30)*U(q));",
            ]
        code.append("    };")
    for k in range(16):
        row = []
        for i, j, wrap in terms(k):
            first = f"x{i}" if i == j else f"2*x{i}"
            second = f"z{j}" if wrap else f"x{j}"
            row.append(f"I({first})*{second}")
        total = " + ".join(row)
        output = f"fold(oriented::finish({total},q),q)"
        if mode != "center" and k < 4:
            output = f"guarded({total})"
        code.append(f"    v[{k}] = {output};")
    return "\n".join(code)+"\n}\n\n"


def layout(mode):
    source = shorter(floor.layout(forward=True, inverse=True))
    source = _replace(source, BANK, WEIGHTS)
    source = _replace(source, "S tail[2*deep];\n    S back[deep];", "S tail[deep];")
    source = _replace(source, "sizeof(Bank)==2831232", "sizeof(Bank)==1782656")
    source = _replace(source, "Back ? table->back[index-deep] : table->tail[index-deep]",
                      "table->tail[index-deep]")
    # The two degree-16 children use natural coefficients and need the normal parent.
    source = _replace(source, "const bool swap = depth>0 && (group&1);",
                      "const bool swap = depth>0 && (group&1) && !(Base==8192 && depth==3);")
    if mode == "wide":
        # Wide correction leaves V rather than U bounds on the first four coefficients.
        source = _replace(source, "swap,direct,depth&1);",
                          "swap,direct,(depth&1) && !(Base==8192 && depth==3));")
    source = _replace(source, "reorder<16,1>(x,scratch,lane,0,(start&2)*4);",
                      "reorder<16,1>(x,scratch,lane,0,0);")
    source = _replace(source, "    run<false,1,131072>(x,q,table,start);\n", "")
    begin = source.index("template<bool Negative>\nPAIR_INLINE void square8")
    end = source.index("PAIR_INLINE int column_lane", begin)
    return source[:begin]+terminal(mode)+source[end:]


def padded(source):
    """Give scalar transfers constant displacements for an unmasked register index."""
    start = source.index("    const int raw =", source.index("int middle_slot("))
    end = source.index("\n}", start)
    source = source[:start]+"""    if constexpr (Stride==256) return 260*(lane%16)+lane/16+16*index;
    if constexpr (Stride==16) return 260*(lane%16)+16*(lane/16)+index;
    return 260*index+lane;"""+source[end:]
    source = _replace(source, "__shared__ TileWord scratch[1024];",
                      "__shared__ TileWord scratch[1039];")
    assert source.count("const int base = middle_slot<Stride>(lane,mask);") == 2
    source = source.replace("const int base = middle_slot<Stride>(lane,mask);",
                            "const int base = middle_slot<Stride>(lane,0);")
    source = source.replace("(base^i)>>2", "(base+(i^mask))>>2")
    source = source.replace("const int address = base^middle_slot<Stride>(0,i);",
                            "const int offset = middle_slot<Stride>(0,i^mask);")
    return source.replace("scratch[address>>2].v[address&3]",
                          "scratch[(base>>2)+(offset>>2)].v[base&3]")


def transfers(eight):
    """Check physical ownership across all four barriers, including both masks."""
    previous = None
    cross = []
    for left, right in ((256, 16), (16, 1), (1, 16), (16, 256)):
        sides = []
        for stride in (left, right):
            owners = {}
            groups = {}
            for lane in range(256):
                logical = vector.outer_lane(lane) if stride == 256 else lane
                group, column = divmod(logical, stride)
                mask = 0
                if left > right and stride == right:
                    mask = (group & 3)*4 if stride == 16 else (group & 2)*4*eight
                if left < right and stride == left and stride == 16:
                    mask = (group & 1)*8
                width = 4 if stride == 16 else 1
                for i in range(16):
                    raw = (16*group+(i ^ mask))*stride+column
                    address = 260*(raw % 16)+raw//16
                    assert address < 4*1039 and address not in owners
                    if width == 4:
                        assert address % 4 == i % 4
                    owners[address] = raw, lane
                    key = lane//(32//width), i//width
                    groups.setdefault(key, set()).add(address % 32)
            assert len(groups) == 128 and all(len(banks) == 32 for banks in groups.values())
            sides.append(owners)
        writes, reads = sides
        for address, (raw, writer) in writes.items():
            assert reads[address][0] == raw
            if previous is not None:
                assert previous[address][1] == writer
        cross.append(sum(writes[a][1]//32 != reads[a][1]//32 for a in writes))
        previous = reads
    assert cross == [3584, 0, 0, 3584]
    # With pitch 256 an eight-lane vector transaction repeats the same four banks.
    assert len({(256*c+r) % 32 for c in range(8) for r in range(4)}) == 4
    assert 3*((1039*16+255)//256)*256 <= 65536
    print("Padded transfers", 4*4096, "cross-warp", cross, "octet", eight)


# Check the compiled terminal with natural roots reconstructed independently of the bank.
TERMINAL_TEST = """
        const U generator = dither_ntt::detail::root_of_order(2*length,q);
        const S edge = S(11*W(q)/8);
        const S half = S(q/2);
        const S inputs[] = {0, 1, -1, half, -half, half+1, -half-1, edge, -edge};
        for (int index : {0,1,2,3,36,69,131070,131071}) {
            U exponent = 1;
            for (int bit=0; bit<17; ++bit)
                if (index & (1<<bit)) exponent += deep>>bit;
            const U t = dither_ntt::detail::power(generator,2*exponent,q);
            if (field==0 && index==36) assert(t==869086091);
            if (field==0 && index==69) assert(t==1166653710);
            for (int sample=0; sample<12; ++sample) {
                Lane x;
                W a[16];
                for (int i=0; i<16; ++i) {
                    S value = inputs[(i+sample)%9];
                    if (sample==9) value = 612343361;
                    if (sample>=10) value = sample==11 && (i&1) ? -612351936 : 612351936;
                    x[i] = value;
                    a[i] = W(int64_t(value)+2*int64_t(q))%q;
                }
                detail::terminal(x.data(),S(q),w,deep+index);
                for (int k=0; k<16; ++k) {
                    W expected = 0;
                    for (int i=0; i<16; ++i) {
                        const int j = (k+16-i)%16;
                        W product = a[i]*a[j]%q;
                        if (i+j>=16) product = product*t%q;
                        expected += product;
                    }
                    assert(-int64_t(q)<8*int64_t(x[k]) && 8*int64_t(x[k])<9*int64_t(q));
                    assert(((W(int64_t(x[k])+q)%q)<<32)%q==expected%q);
                }
            }
        }
"""


def host():
    source = vector.host_source(octet.host_source())
    source = _replace(source, "if constexpr (Stride==1) return Forward ? (lane&2)*4 : 0;",
                      "if constexpr (Stride==1) return 0;")
    source = _replace(source, "            detail::run<false,1,131072>(x[lane].data(),q,w,start);\n", "")
    source = _replace(source, "W(length/4)", "W(size/16)")
    anchor = "        assert(w->first[0].value==S(q));"
    source = _replace(source, anchor, anchor+TERMINAL_TEST)
    return source.replace("tail[3*deep+", "tail[")


def padded_host(eight, *, row=False):
    source = vector.host_source(octet.host_source()) if eight else host()
    tiles = 1088 if row else 1039
    return _replace(source, "TileWord scratch[1024];", f"TileWord scratch[{tiles}];")


def compare(folder):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    counts = {}
    original = floor.layout(forward=True, inverse=True)
    sources = {"octet": original, **{mode: layout(mode) for mode in MODES}}
    sources["padded octet"] = padded(original)
    sources["padded high"] = padded(sources["high"])
    sources["row octet"] = middle_layout(original)
    sources["row high"] = middle_layout(sources["high"])
    for mode, source in sources.items():
        (folder/rounded.LAYOUT).write_text(source)
        total = 770*8257*256
        for name, body, ops in kernel_bodies(folder, "#include <gfn_pair_transform.cuh>\n"):
            total += sum(ops.values())*len(quartet.FIELDS)*(quartet.N//16)
            if "middle" not in name:
                assert sum(ops.values()) == (1022 if "ILb1E" in name else 1039)
                continue
            assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
            for direction in ("ld", "st"):
                assert ops[direction+".shared.b32"] == 32
                assert ops[direction+".shared.v4.b32"] == 8
            loads = sum(n for op, n in ops.items() if op.startswith("ld.global"))
            halves = sum(n*(1+("wide" in op)) for op, n in ops.items()
                         if op.startswith(("mad.", "mul.")))
            print(mode, "middle, global loads, multiply halves", sum(ops.values()), loads, halves)
            print("Product opcodes", {op: n for op, n in sorted(ops.items())
                                       if op.startswith(("mad.", "mul."))})
            vector.live_profile(body, sum(ops.values()))
            assert loads == (80 if mode.endswith("octet") else 78)
        counts[mode] = total
        assert counts["octet"] == 8033501696
        print("Total, saved %", total, round(100*(1-total/counts["octet"]), 7))
    assert min(MODES, key=counts.get) == "high"
    assert counts["padded high"] < counts["padded octet"] < counts["octet"]
    print("Matched padded saving %", 100*(1-counts["padded high"]/counts["padded octet"]))
    assert counts["row high"] < counts["padded high"] < counts["row octet"]
    print("Matched row saving %", 100*(1-counts["row high"]/counts["row octet"]))
    return sources


def connected_counts(folder, sources):
    """Check the changed recovery constants in the isolated and cooperative kernels."""
    from gfn_floor_weight import CASES, PLAN, STUB, counts, split
    from gfn_ring_t4 import columns

    for name, content in split.Trial.payload().items():
        if name.endswith((".h", ".cuh")):
            (folder/name).write_text(content)
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/"cooperative_groups.h").write_text(STUB)
    for point in ("one", "four"):
        shift, d, _ = CASES[point]
        for variant, scale in (("octet", 4), ("row high", 8)):
            (folder/PLAN).write_text(quartet.plan(d, shift, omitted_scale=scale))
            source = split.columns(columns(sources[variant]))
            (folder/split.LAYOUT).write_text(source)
            stats = counts(folder)
            assert len(stats) == 9
            assert stats["middle"][0] == (2382 if scale == 4 else 2156)
            for multiplier in (1, 3):
                assert stats["carry", multiplier][0] == 770
            if scale == 4:
                baseline = stats
            else:
                assert stats["middle"][1] == baseline["middle"][1]
                for key in baseline:
                    if key != "middle":
                        assert stats[key] == baseline[key], (key, stats[key], baseline[key])
            print(point, variant, "boundary instructions",
                  [stats[k, 1][0] for k in ("carry", "ring", "split")])


def sensitivity():
    """Price explicit conversion fractions at matched workloads and fixed other charges."""
    from decimal import Decimal, localcontext
    from gfn_ring_interval_cost import EXPECTED, REFERENCE, prices

    def saving(steps):
        lanes = len(quartet.FIELDS)*(quartet.N//16)
        old = steps*lanes*(1039+2382+1022) + 770*((steps-1)*quartet.N+8257*256)
        return Decimal(steps*lanes*(2382-2156))/old

    with localcontext() as ctx:
        ctx.prec = 60
        mixed, plain, draw, export = REFERENCE
        old = prices(*REFERENCE)
        assert tuple(round(x, 6) for x in old) == EXPECTED
        print("Virtual interval saving %", *(round(100*saving(n), 8) for n in (1584, 1537)))
        for fraction in (Decimal("0.25"), Decimal(1)):
            rates = mixed*(1-fraction*saving(1584)), plain*(1-fraction*saving(1537))
            new = prices(*rates, draw, export)
            for x, y in zip(old, new, strict=True):
                print("Conversion, total, difference, percent, speedup", fraction,
                      round(y, 6), round(x-y, 6), round(100*(1-y/x), 6), round(x/y, 8))



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all word and timing checks")
    parser = ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--static", action="store_true", help="check bounds and compiler costs only")
    parser.add_argument("--row-only", action="store_true", help="replay only the earlier row layout")
    args = parser.parse_args()
    bounds()
    transfers(True)
    transfers(False)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        sources = compare(folder)
        connected_counts(folder, sources)
        if not args.static:
            layouts = ("row",) if args.row_only else ("row", "padded")
            for placement in layouts:
                for mode in ("high", "octet"):
                    name = placement+" "+mode
                    print("Host replay", name)
                    (folder/rounded.LAYOUT).write_text(sources[name])
                    eight = mode == "octet"
                    quartet.check(folder, host_program=lambda: padded_host(eight, row=placement=="row"),
                                  omitted_scale=4 if eight else 8)
        sensitivity()
