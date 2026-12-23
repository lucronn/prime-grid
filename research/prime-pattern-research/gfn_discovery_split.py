"""Spatially split the last two inverse fields of the tiled parity square."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_centered_pair import variant
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_kernel import kernel, plan, sources
from gfn_discovery_shift_order import half_field, rejected, words
from gfn_dither_columns_ptx import kernel_bodies
from gfn_dither_device import initializer
from gfn_five_sources import _replace


EPOCHS = 130
HEADER = kernel.dispatch.HEADER
TABLE = kernel.dispatch.TABLE


ENCODED = ("tagged", "masked", "late", "packed")


def word(block, epoch, encoded=False):
    if block < 8:
        upper = epoch+128*encoded if epoch < 127 else 255
    else:
        upper = epoch-1 if 1 <= epoch <= 128 else 255
    value = upper << 24
    if block < 18 and epoch < 127:
        tile, half, action = epoch, block, 2
    elif block >= 18 and epoch != 1:
        tile = 127 if epoch == 0 else epoch-2
        half, action = block-18, 2 if epoch == 0 else 1
    else:
        return value
    field, side = divmod(half, 2)
    return value | ((11*tile+field) << 13) | (field << 4) | (side << 3) | action


def table(encoded=False):
    return initializer(initializer(word(b, e, encoded) for e in range(EPOCHS)) for b in range(40))


def audit(epochs, encoded=False):
    """Allow arbitrary interleavings between barriers. Use eight-column units."""
    assert len(epochs) == EPOCHS and all(len(row) == 40 for row in epochs), "table extent"
    inverse, forward = {}, {}
    carries = [[] for _ in range(32)]
    visits = Counter()
    for e, row in enumerate(epochs):
        for b, code in enumerate(row):
            half = half_field(code)
            tile = code >> 24
            if encoded and tile != 255:
                assert (tile >= 128) == (b < 8), "bad upper role"
                if b < 8:
                    assert (code >> 3) & 7 == b and code & 3 == 2, "bad paired inverse"
                    tile -= 128
            visits[code & 3] += 1
            if half is not None:
                cells = inverse if code & 3 == 2 else forward
                for j in (2*half, 2*half+1):
                    assert j not in cells, "duplicate wide"
                    cells[j] = e
            if tile == 255:
                continue
            assert tile < 128, "invalid tile"
            if b < 8:
                j = 44*tile+36+b
                assert j not in inverse, "duplicate narrow"
                inverse[j] = e
                visits["narrow"] += 1
            else:
                times = carries[b-8]
                assert len(times) == tile, "carry order"
                times.append(e)
    assert set(inverse) == set(forward) == set(range(44*128)), "missing columns"
    assert all(len(times) == 128 for times in carries), "missing carry"
    for t, when in enumerate(zip(*carries, strict=True)):
        packets = range(44*t, 44*(t+1))
        assert max(inverse[i] for i in packets) < min(when), "late inverse"
        assert max(when) < min(forward[i] for i in packets), "early forward"
    for row in range(512):
        first = carries[row//16][0]
        final = carries[((row-1)%512)//16][-1]
        for f in range(11):
            assert inverse[44*127+4*f+3] < first < final, "seam"
    live = [sum(inverse[i] <= e <= forward[i] for i in inverse) for e in range(EPOCHS)]
    assert max(live) == 176
    assert visits == {0: 76, 1: 2816, 2: 2308, "narrow": 1016}
    return visits, live


def validate():
    rows = words(table(), EPOCHS)
    visits, live = audit(rows)
    print("Wide and narrow roles, peak and cumulative live half-fields",
          dict(visits), max(live)//2, sum(live)//2)
    tests = 0
    for b in range(8):
        for e, tile, reason in ((0, 1, "duplicate narrow"), (1, 255, "missing columns"),
                                (126, 128, "invalid tile")):
            changed = [row.copy() for row in rows]
            changed[e][b] = (changed[e][b] & 0xffffff) | (tile << 24)
            rejected(lambda: audit(changed), reason)
            tests += 1
        changed = [row.copy() for row in rows]
        changed[0][b], changed[1][b] = changed[1][b], changed[0][b]
        rejected(lambda: audit(changed), "late inverse")
        tests += 1
    for b in range(18, 40):
        changed = [row.copy() for row in rows]
        changed[1][b] |= changed[2][b] & 0xffffff
        changed[2][b] &= 0xff000000
        rejected(lambda: audit(changed), "early forward")
        tests += 1
        if b % 2:
            changed = [row.copy() for row in rows]
            changed[1][b] |= changed[0][b] & 0xffffff
            changed[0][b] &= 0xff000000
            rejected(lambda: audit(changed), "seam")
            tests += 1
    assert tests == 65
    tagged_rows = words(table(True), EPOCHS)
    assert audit(tagged_rows, True) == (visits, live)
    errors = Counter()

    def mutate(epoch, block, mask, reason):
        changed = [row.copy() for row in tagged_rows]
        changed[epoch][block] ^= mask
        rejected(lambda: audit(changed, True), reason)
        errors[reason] += 1

    for block in range(8):
        mutate(0, block, 1 << 31, "bad upper role")
        mutate(0, block, 1 << 3, "bad paired inverse")
        mutate(126, block, 1 << 24, "missing columns")  # 254 turns into the idle marker.
        mutate(127, block, 1 << 31, "bad upper role")
    for block in range(8, 40):
        mutate(1, block, 1 << 31, "bad upper role")
        mutate(128, block, 1 << 31, "missing carry")
    rejected(lambda: audit(tagged_rows+[[0]*40], True), "table extent")
    errors["table extent"] += 1
    print("Rejected original and encoded changes", tests, sum(errors.values()), dict(errors))


NARROW = """
// Eight adjacent columns per warp group. Preserve the XOR-16 partner
// and the wide kernel's column permutation at both shared strides.
OCTET_INLINE int narrow_lane(int physical) {
    return physical ^ ((physical & 8)*53);
}

OCTET_INLINE Column narrow_job(int id, int tile, U* work, const Bank* roots) {
    const int field = 9+id/4;
    return {work+(tile*fields+field)*plane+(id%4)*8, roots+field, 2};
}
"""


def split(base, mode="split"):
    if mode not in ("split", "bounded", "shared", "deferred", *ENCODED):
        raise ValueError("unknown split placement")
    data = variant(base, "skipped")
    code = _replace(data[HEADER], "epochs = 142", "epochs = 130")
    marker = "#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<bool Inverse>"
    code = _replace(code, marker, NARROW+"\n"+marker)
    code = _replace(code, "template<bool Inverse>\nOCTET_INLINE void column(",
                    "template<bool Inverse, bool Narrow=false>\nOCTET_INLINE void column(")
    code = _replace(code, '    asm volatile("barrier.sync 1, 512;" ::: "memory");', """
    if constexpr (Narrow) {
        asm volatile("barrier.sync 3, 256;" ::: "memory");
    } else {
        asm volatile("barrier.sync 1, 512;" ::: "memory");
    }""".strip("\n"))
    data[HEADER] = _replace(code, """        } else {
            const int t = carry_tile(word);""", """        } else if (id<8) {
            const int tile = carry_tile(word);
            if (lane<threads+256 && tile<tiles) {
                const auto job = narrow_job(id,tile,work,roots);
                column<true,true>(job,storage[1].column,narrow_lane(lane-threads));
            }
        } else {
            const int t = carry_tile(word);""")
    style = {"tagged":"split", "masked":"bounded", "late":"deferred", "packed":"bounded"}
    dispatch = style.get(mode, mode)
    if dispatch != "split":
        data[HEADER] = specialize(data[HEADER], dispatch)
    if mode in ENCODED:
        data[HEADER] = tagged(data[HEADER], mode)
    data[TABLE] = table(mode in ENCODED)
    return data


def tagged(code, mode):
    start = code.index("        } else if (id<8) {")
    end = code.index("        } else {", start)
    condition = code.index("if (lane<threads+256", start)
    body = code[code.index("\n", condition)+1:code.index("\n            }", condition)]
    if mode == "packed":
        body = _replace(body, "narrow_job(id,tile,work,roots)", "narrow_job((word>>3)&7,tile,work,roots)")
    code = code[:start]+code[end:]
    position = code.index("\n            }", code.index("advance<A>"))
    return code[:position]+"""
            } else if (t!=255 && lane<threads+256) {
                const int tile = t-128;
"""+body+code[position:]


def specialize(code, mode):
    code = _replace(code, "return physical ^ ((physical & 8)*53);",
                    "const U u = U(physical)&255u;\n    return int(u ^ ((u&8u)*53u));")
    code = _replace(code, "const int field = 9+id/4;", "const int field = 9+((id>>2)&1);")
    code = _replace(code, "(id%4)*8", "(id&3)*8")
    if mode == "bounded":
        return code
    if mode == "deferred":
        return _replace(code, """                const auto job = narrow_job(id,tile,work,roots);
                column<true,true>(job,storage[1].column,narrow_lane(lane-threads));""",
                        """                int b = id, u = lane;
                asm volatile("" : "+r"(b), "+r"(u));
                const auto job = narrow_job(b,tile,work,roots);
                column<true,true>(job,storage[1].column,narrow_lane(u-threads));""")
    code = _replace(code, "template<bool Inverse, bool Narrow=false>", "template<bool Inverse>")
    code = _replace(code, "Column job, S* shared, int lane)", "Column job, S* shared, int lane, bool narrow)")
    code = _replace(code, "if constexpr (Narrow)", "if (narrow)")
    start = code.index("        if (lane<threads) {")
    end = code.index("            if (t<tiles)", start)
    return code[:start]+"""        const int t = carry_tile(word);
        if (lane<threads || id<8) {
            const bool narrow = lane>=threads;
            if (narrow && (lane>=threads+256 || t>=tiles)) continue;
            const auto job = narrow ? narrow_job(id,t,work,roots) : decode(word,work,roots);
            if (job.action==1) column<false>(job,storage[0].column,lane,false);
            if (job.action==2) {
                const int mapped = narrow ? narrow_lane(lane-threads) : lane;
                column<true>(job,storage[int(narrow)].column,mapped,narrow);
            }
        } else {
"""+code[end:]


def virtual(folder, data):
    for name, source in data.items():
        (folder/name).write_text(source)
    (folder/"cuda_runtime.h").write_text(kernel.RUNTIME+kernel.WARP+kernel.EXTRA+kernel.SHUFFLE)
    (folder/"cooperative_groups.h").write_text(kernel.STUB)
    return {name: (body, ops) for name, body, ops in kernel_bodies(folder, "#include <square.cu>\n")}


def device(p, mode="split"):
    base = sources(p)
    with TemporaryDirectory() as tmp:
        before = virtual(Path(tmp), variant(base, "skipped"))
        after = virtual(Path(tmp), split(base, mode))
    assert len(before) == 7 and before.keys() == after.keys()
    pipelines = 0
    for name, (body, ops) in after.items():
        old, old_ops = before[name]
        if "pipeline" not in name:
            assert body == old, name
            continue
        pipelines += 1
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        assert body.count("barrier.sync 3, 256;") == 1
        assert ops["bar.sync"] == ops["bar.warp.sync"] == ops["ld.const.b32"] == 1
        assert ops["st.global.b8"] == 1 and ops["ld.global.b8"] == 4
        print("Pipeline, old and new virtual instructions", name.split("ILi")[1][0],
              sum(old_ops.values()), sum(ops.values()))
    assert pipelines == 2


HOST = """
template<bool Before>
void narrow_pass(U* data, const Bank* bank, S* scratch) {
    tr::ColumnWords sent[threads];
    for (int capture=Before ? 0 : 1; capture>=0; --capture) {
        for (int u=255; u>=0; --u) {
            const int lane = ring::narrow_lane(u);
            assert(lane>=0 && lane<512 && !(lane&8));
            assert((lane^16)==ring::narrow_lane(u^16));
            tr::column_phase<Before,true,false>(data,data,bank,bank->first[0].value,
                                                 scratch,lane,sent,bool(capture));
        }
    }
}
"""

HOST_JOB = """
                if (block<8) {
                    const auto job = narrow_job(block,t,work.data(),table.data());
                    S scratch[8192];
                    assert(t<127 && t==e && job.bank-table.data()==9+block/4);
                    const auto start = job.address-work.data();
                    assert(start==((t*11+9+block/4)*512*32)+(block%4)*8);
                    narrow_pass<true>(job.address,job.bank,scratch);
                    narrow_pass<false>(job.address,job.bank,scratch);
                    for (int r=0; r<rows; ++r) {
                        const auto at = start+r*width;
                        assert(std::equal(work.data()+at,work.data()+at+8,inverse.data()+at));
                    }
                    ++narrow;
                    continue;
                }"""


def physical(mode="split"):
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage(folder, split(sources(), mode))
        path = folder/"tiled.hpp"
        code = path.read_text()
        entry = "template<int A>\nvoid boundary("
        code = _replace(code, entry, HOST+"\n"+entry)
        code = _replace(code, "advances = 0;", "advances = 0, narrow = 0;")
        skip = "                if (t==255) continue;"
        job = HOST_JOB
        if mode in ENCODED:
            job = _replace(job, "if (block<8) {", "if (t>=128) {\n                    const int tile = t-128;")
            lane = "(word>>3)&7" if mode == "packed" else "block"
            job = _replace(job, "narrow_job(block,t,", "narrow_job("+lane+",tile,")
            job = _replace(job, "t<127 && t==e", "block<8 && tile<127 && tile==e")
            job = _replace(job, "t*11", "tile*11")
        code = _replace(code, skip, skip+job)
        code = _replace(code, "counts[2]==2816 && counts[0]==blocks*epochs-5632",
                        "counts[2]==2308 && counts[0]==76 && narrow==1016")
        path.write_text(code)
        # After the second middle, reuse the obsolete ordinary image to save
        # the pipeline input while replaying the independent out-of-place exit.
        source = Path(__file__).with_name("gfn_discovery_parity_chain.cpp").read_text()
        source = _replace(source, "    edge_columns<true>(work,work,table);",
                          "    ordinary = work;\n    edge_columns<true>(work,work,table);")
        source = _replace(source, "    standalone<3>(work,draws,ordinary,current,next);", """
    work.swap(ordinary);
    standalone<3>(reference,draws,ordinary,current,next);
    std::fill(comparison.begin(),comparison.end(),2);
    boundary<3>(work,reference,ordinary,table,draws,current,comparison);
    assert(comparison==next);
    edge_columns<false>(reference,ordinary,table);
    assert(reference==work);
    std::cout << "Matched all second forward words " << reference.size() << std::endl;""")
        replay = folder/"split_chain.cpp"
        replay.write_text(source)
        compile_staged(folder, source=replay)


if __name__ == "__main__":
    from gfn_discovery_ordinary import plan as second

    if not __debug__:
        raise RuntimeError("Enable mapping and oracle checks")
    validate()
    for placement in ("split", "late"):
        print("Placement", placement)
        device(plan(), placement)
        device(second(), placement)
        physical(placement)
