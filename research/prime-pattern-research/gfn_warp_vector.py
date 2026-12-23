"""Check four-word shared transposes in the signed quartet and octet GFN squares."""

from argparse import ArgumentParser
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from gfn_dither_columns_ptx import kernel_bodies
from gfn_five_sources import _replace
from gfn_warp_exchange import EXTRA, RUNTIME, WARP, rounded
import gfn_warp_octet as octet
import gfn_warp_quartet as quartet


# Compile the same scalar and vector operations for the CPU block replay.
# A tile always owns arrays of four words, including on its scalar sides.
TILE = """
struct alignas(16) TileWord {
    S v[4];
};
static_assert(sizeof(TileWord)==16 && alignof(TileWord)==16);

// At stride 256 each warp spans four consecutive logical rows by
// exchanging lane bits 3 and 5. The low three sector bits stay fixed.
PAIR_INLINE int outer_lane(int lane) {
    return (lane & 215) | ((lane & 8)<<2) | ((lane & 32)>>2);
}

template<int Stride>
PAIR_INLINE int middle_slot(int lane, int index) {
    if constexpr (Stride==256) lane = outer_lane(lane);
    const int raw = (16*(lane/Stride)+index)*Stride+lane%Stride;
    // Move the middle nibble to the bottom and fold the other two
    // into bank bits 2..4, keeping consecutive groups of four aligned.
    const int v = (raw & 0xf00) | ((raw & 15)<<4) | ((raw & 0xf0)>>4);
    return v ^ ((v>>3) & 12) ^ ((v>>4) & 16);
}

template<int Stride>
PAIR_INLINE void store_middle(const S* x, TileWord* scratch, int lane, int mask) {
    const int base = middle_slot<Stride>(lane,mask);
    if constexpr (Stride==16) {
        #pragma unroll
        for (int i=0; i<16; i+=4) {
            const TileWord words{{x[i],x[i+1],x[i+2],x[i+3]}};
            scratch[(base^i)>>2] = words;
        }
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const int address = base^middle_slot<Stride>(0,i);
            scratch[address>>2].v[address&3] = x[i];
        }
    }
}

template<int Stride>
PAIR_INLINE void load_middle(S* x, const TileWord* scratch, int lane, int mask) {
    const int base = middle_slot<Stride>(lane,mask);
    if constexpr (Stride==16) {
        #pragma unroll
        for (int i=0; i<16; i+=4) {
            const TileWord words = scratch[(base^i)>>2];
            x[i] = words.v[0];
            x[i+1] = words.v[1];
            x[i+2] = words.v[2];
            x[i+3] = words.v[3];
        }
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const int address = base^middle_slot<Stride>(0,i);
            x[i] = scratch[address>>2].v[address&3];
        }
    }
}
"""


def layout(original):
    """Replace only the middle exchange and its stride-256 global addressing."""
    start = original.index("#if defined(__CUDACC__) || defined(__CUDA__)\ntemplate<int From, int To>")
    end = original.index("template<int Stride>\nPAIR_INLINE int column_slot", start)
    source = original[:start]+TILE+"""
#if defined(__CUDACC__) || defined(__CUDA__)
template<int From, int To>
PAIR_INLINE void reorder(S* x, TileWord* scratch, int lane, int from_mask, int to_mask) {
    store_middle<From>(x,scratch,lane,from_mask);
    if constexpr (From==1 || To==1) __syncwarp(0xffffffffu);
    else __syncthreads();
    load_middle<To>(x,scratch,lane,to_mask);
}

"""+original[end:]
    source = _replace(source, "__shared__ S scratch[4096];", "__shared__ TileWord scratch[1024];")
    return _replace(source, "physical*4096+lane;", "physical*4096+outer_lane(lane);")


HOST = """
template<int From, int To, bool Forward>
void vector_transpose(std::array<Lane,256>& x) {
    detail::TileWord scratch[1024];
    for (int lane=0; lane<256; ++lane) {
        const int store = Forward ? 0 : mask<From,false>(lane);
        detail::store_middle<From>(x[lane].data(),scratch,lane,store);
    }
    for (int lane=0; lane<256; ++lane) {
        const int load = Forward ? mask<To,true>(lane) : 0;
        detail::load_middle<To>(x[lane].data(),scratch,lane,load);
    }
}

template<int From, int To>
void verify_vector() {
    std::array<Lane,256> original, candidate;
    for (int lane=0; lane<256; ++lane) {
        const int logical = From==256 ? detail::outer_lane(lane) : lane;
        for (int i=0; i<16; ++i) original[logical][i] = candidate[lane][i] = 16*lane+i;
    }
    transpose<From,To,(From>To)>(original);
    vector_transpose<From,To,(From>To)>(candidate);
    for (int lane=0; lane<256; ++lane) {
        const int logical = To==256 ? detail::outer_lane(lane) : lane;
        assert(candidate[lane]==original[logical]);
    }
}
"""


def host_source(original):
    """Use the device tile operations for every middle pass in the full square."""
    start = original.index("void replay(")
    end = original.index("    columns<true>", start)
    replay = original[start:end]
    if replay.count("transpose<") != 4 or replay.count("line[lane+") != 2:
        raise ValueError("unexpected middle replay layout")
    replay = replay.replace("transpose<", "vector_transpose<")
    replay = replay.replace("line[lane+", "line[detail::outer_lane(lane)+")
    source = original[:start]+HOST+"\n"+replay+original[end:]
    return _replace(source, """    verify_transpose<256,16,256>();
    verify_transpose<16,1,256>();""", """    verify_vector<256,16>();
    verify_vector<16,1>();
    verify_vector<1,16>();
    verify_vector<16,256>();""")


def outer_lane(lane):
    return lane ^ (40 if bool(lane & 8) != bool(lane & 32) else 0)


def physical(raw):
    group, offset = divmod(raw, 256)
    row, column = divmod(offset, 16)
    return (group*256+column*16+row) ^ ((column & 6)*2) ^ ((group & 1)*16)


def side(stride, exchange, eight):
    """Return the logical word and accessing lane at every physical address."""
    table = []
    owners = {}
    for lane in range(256):
        logical = outer_lane(lane) if stride == 256 else lane
        group, column = divmod(logical, stride)
        forward, inverse = (group & 3)*4, (group & 1)*8
        if eight and stride == 1:
            forward, inverse = (group & 2)*4, 0
        mask = {"none": 0, "forward": forward, "inverse": inverse}[exchange]
        addresses = []
        for i in range(16):
            raw = (16*group+(i ^ mask))*stride+column
            position = physical(raw)
            addresses.append(position)
            owners[position] = raw, lane
            assert position == addresses[0] ^ physical(stride*i)
            if stride == 16:
                assert position == (addresses[i & ~3] & ~3)+(i % 4)
        table.append(addresses)
    assert sorted(owners) == list(range(4096))
    assert len({raw for raw, _ in owners.values()}) == 4096
    # A warp-wide four-word instruction breaks into four 128-byte groups.
    width = 4 if stride == 16 else 1
    for start in range(0, 256, 32//width):
        for i in range(0, 16, width):
            banks = {address % 32 for row in table[start:start+32//width]
                     for address in row[i:i+width]}
            assert len(banks) == 32
    return owners


def addresses(eight):
    assert sorted(outer_lane(i) for i in range(256)) == list(range(256))
    conflicts = 0
    for warp in range(0, 256, 32):
        lanes = range(warp, warp+32)
        assert len({outer_lane(i)//8 for i in lanes}) == 4
        assert len({outer_lane(i)//32 for i in lanes}) == 2
        for register in range(16):
            # Omitting the global and shared lane exchange costs two-way conflicts.
            damaged = {physical(256*register+i) % 32 for i in lanes}
            assert len(damaged) == 16
            conflicts += 1
    previous = None
    totals = []
    for left, right in ((256, 16), (16, 1), (1, 16), (16, 256)):
        write = side(left, "none" if left > right else "inverse", eight)
        read = side(right, "forward" if left > right else "none", eight)
        cross_warp = cross_lane = 0
        for address, (logical, writer) in write.items():
            target, reader = read[address]
            assert logical == target
            if previous is not None:
                assert previous[address][1] == writer
            cross_warp += writer//32 != reader//32
            cross_lane += writer != reader
        assert cross_lane > 0 and bool(cross_warp) == (min(left, right) != 1)
        totals.append((cross_lane, cross_warp))
        previous = read
    print("Transfers, 128-byte groups, omitted-swap conflicts", 4*4096, 8*4096//32, conflicts)
    print("Cross-lane and cross-warp words per exchange", totals)


def live_profile(body, instruction_count):
    """Count live words in the straight-line Clang output, before native scheduling."""
    first, last = {}, {}
    rows, cuts = [], []
    for line in body.splitlines():
        text = line.split("//")[0].strip()
        if not text or text.startswith("."):
            continue
        assert text.endswith(";") and not text.startswith(("@", "bra", "call", "jmp"))
        op = text[:-1].split()[0]
        args = text[len(op):-1].strip()
        index = len(rows)
        if op.startswith("bar.") or op == "ret":
            cuts.append(index)
        registers = re.findall(r"%(?:rd|r|p)\d+", args)
        outputs = 0
        if not op.startswith(("st.", "bar.", "ret")):
            delimiter = "}" if args.startswith("{") else ","
            outputs = args.partition(delimiter)[0].count("%")
            assert 1 <= outputs <= 4
        for reg in registers[:outputs]:
            assert reg not in first
            first[reg] = index
        for reg in registers[outputs:]:
            assert first[reg] < index
            last[reg] = index
        rows.append((registers[:outputs], registers[outputs:]))
    assert len(rows) == instruction_count and len(cuts) == 5 and cuts[-1]+1 == len(rows)

    def words(reg):
        if reg.startswith("%p"):
            return 0
        return 2 if reg.startswith("%rd") else 1

    # A value lives from the end of its definition until its last use.
    changes = [0]*len(rows)
    for reg, end in last.items():
        changes[first[reg]] += words(reg)
        changes[end] -= words(reg)
    profile = []
    live = 0
    for change in changes:
        live += change
        profile.append(live)

    # Independently reconstruct the live set at every boundary backwards.
    active = set()
    predicates = 0
    for (dest, inputs), count in zip(reversed(rows), reversed(profile), strict=True):
        assert sum(map(words, active)) == count
        predicates = max(predicates, sum(reg.startswith("%p") for reg in active))
        active.difference_update(dest)
        active.update(inputs)
    assert not active
    peaks = [max(profile[a+1:b]) for a, b in zip([-1]+cuts[:-1], cuts, strict=True)]
    print("Peak virtual words between barriers, peak predicates", peaks, predicates)


def compare(folder, terminal):
    (folder/"cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder/rounded.ARITHMETIC).write_text(rounded.arithmetic())
    baseline = terminal.layout()
    controls = {}
    totals = []
    for vector, source in ((False, baseline), (True, layout(baseline))):
        (folder/rounded.LAYOUT).write_text(source)
        total = 770*8257*256
        for name, body, ops in kernel_bodies(folder, "#include <gfn_pair_transform.cuh>\n"):
            if vector:
                old = controls[name]
                assert {k: v for k, v in ops.items() if ".global." in k} == {
                    k: v for k, v in old.items() if ".global." in k}
                if "middle" not in name:
                    assert ops == old
            else:
                controls[name] = ops
            if "middle" in name:
                assert ops["bar.sync"] == ops["bar.warp.sync"] == 2
                for direction in ("ld", "st"):
                    assert ops[direction+".shared.b32"] == (32 if vector else 64)
                    assert ops[direction+".shared.v4.b32"] == (8 if vector else 0)
                print("Vector, middle virtual instructions", vector, sum(ops.values()))
                live_profile(body, sum(ops.values()))
            total += sum(ops.values())*len(quartet.FIELDS)*(quartet.N//16)
        totals.append(total)
    before, after = totals
    assert before == (8_838_021_632 if terminal is octet else 8_954_806_784)
    assert 100*after < 98*before
    print("Whole-step virtual totals, saved %", before, after, 100*(1-after/before))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable permutation and arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--static", action="store_true")
    args = parser.parse_args()
    for terminal in (quartet, octet):
        print(terminal.__name__)
        addresses(terminal is octet)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            compare(folder, terminal)
            if not args.static:
                quartet.check(folder, host_program=lambda: host_source(terminal.host_source()),
                              omitted_scale=4 if terminal is octet else 2)
