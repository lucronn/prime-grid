"""Conservative LRU interference bounds for the tile-first eight-run FIFO."""

from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_aligned_octet_reuse as reuse
from gfn_ring_stream import FIELDS, IMAGE, SECTORS, roots


REQUESTS = 6*IMAGE+4*SECTORS+512*(FIELDS+1)
WAYS = (12, 14, 16)
MAPS = ("fully", "low", "fold", "mix")
# Minimum over orders, by increasing capacity, from the literal data-only replay.
BARE_MARGIN = {
    "fully": (415.487, 213.157, 225.433),
    "low": (158.406, 246.385, 245.983),
    "fold": (531.886, 422.128, 279.159),
    "mix": (496.143, 323.227, 241.548),
}


def root_offsets():
    first, back = roots()
    offsets = {x//4 for x in first} | {32768+x//4 for x in back}
    assert (len(first), len(back), len(offsets)) == (410, 102, 130)
    return sorted(offsets)


STACK = r"""
class Cache {
    static constexpr int set_count = 8192;
    static constexpr int depth = 16;
    struct Line {
        int tag = -1, gap = depth;
    };
    struct Set {
        std::array<Line,depth> stack;
        int transfers[depth+1]{};
        int requests = 0, roots = 0;
    };
    Index mapping;
    std::vector<Set> sets;
"""

REPLAY = r"""
public:
    explicit Cache(int, Index mode=Index::fully) : mapping(mode), sets(set_count) {
        constexpr int pitch = 2831232/32;
        constexpr int offsets[] = {ROOT_OFFSETS};
        if (placement == 2) {
            for (int i=0; i<fields; ++i)
                for (int offset : offsets)
                    ++sets[bucket(image+4*mib+i*pitch+offset)].roots;
        }
    }

    void touch(int logical, bool write) {
        const int tag = physical(logical);
        auto& set = sets[bucket(tag)];
        ++set.requests;
        auto& stack = set.stack;
        int distance = 0;
        while (distance < depth && stack[distance].tag != tag) ++distance;
        // Gap tracks the worst reuse distance back to the most recent write.
        const int gap = distance == depth ? depth : std::max(distance,stack[distance].gap);
        ++set.transfers[write ? gap : distance];
        for (int i=std::min(depth-1,distance); i>0; --i) stack[i] = stack[i-1];
        stack[0] = {tag,write ? 0 : gap};
    }

    Counters drained() const {
        int requests = 0, roots = 0, peak = 0;
        for (const auto& set : sets) {
            requests += set.requests;
            roots += set.roots;
            peak = std::max(peak,set.roots);
        }
        require(requests == 6*image+4*mib+rows*(fields+1));
        require(roots == (placement ? 1430 : 0) && peak < 12);
        for (int ways : {12,14,16}) {
            int bare = 0, extra = 0, fills = 0;
            for (const auto& set : sets) {
                const int reserved = ways-set.roots;
                for (int i=ways; i<=depth; ++i) bare += set.transfers[i];
                for (int i=reserved; i<ways; ++i) extra += set.transfers[i];
                fills += set.roots*(1+set.requests/(reserved+1));
            }
            std::printf("%d %d %d %d %d\n",ways,bare,extra,fills,peak);
        }
        return {requests,0,0};
    }
};
"""

MAIN = r"""
int main() {
    auto plan = eight_run();
    for (Index map : {Index::low,Index::fold,Index::mix})
        for (Order order : {Order::phase,Order::striped}) {
            placement = 0;
            Boundary{Layout{Plan::records},Cache(0,map)}.run(order);
            placement = 2;
            replay_retimed(plan,0,order,map);
        }
}
"""


def indexed(schedule=None):
    """Replace only the LRU counter, retaining the exact maps and both traces."""
    source = reuse.simulator().split("int main()")[0]
    main = MAIN
    if schedule is not None:
        # The signed seed reads the two final digits of each field's second half.
        source = reuse._replace(source, "for (int j=held; j<tiles*tasks; ++j) require(live[slot(j)] == j);",
                                "for (int j=held+1; j<tiles*tasks; j+=2) require(live[slot(j)] == j);")
        epochs = []
        for inv, carry, fwd in schedule:
            if not (inv or carry or fwd):
                continue
            tile = carry[0]//reuse.WIDTH if carry else -1
            if carry:
                assert carry == list(range(tile*reuse.WIDTH, (tile+1)*reuse.WIDTH))
            columns = ["{"+",".join(map(str, group))+"}" for group in (inv, fwd)]
            epochs.append("{"+",".join([*columns, str(tile)])+"}")
        init = "Schedule plan{"+",\n".join(epochs)+"};\n    verify_retimed(plan,held);"
        main = reuse._replace(main, "auto plan = eight_run();", init)
    prefix = source[:source.index("class Cache {")]
    bucket = source[source.index("    int bucket("):source.index("    void detach(")]
    suffix = source[source.index("// Every column block"):]
    replay = REPLAY.replace("ROOT_OFFSETS", ",".join(map(str, root_offsets())))
    code = "#include <algorithm>\n"+prefix+STACK+bucket+replay+suffix+main
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"stacks"
        run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
             "-Wno-unused-function", "-Wno-unused-const-variable", "-x", "c++", "-", "-o", binary],
            input=code, text=True, check=True, timeout=20)
        output = run([binary], text=True, capture_output=True, check=True, timeout=30).stdout
    rows = iter(output.splitlines())
    for name in MAPS[1:]:
        for striped in (False, True):
            controls = {}
            for w in WAYS:
                size, control, extra, fills, peak = map(int, next(rows).split())
                assert size == w and extra == fills == peak == 0
                controls[w] = control
            for w in WAYS:
                size, bare, extra, fills, peak = map(int, next(rows).split())
                assert size == w and 0 < peak < w
                yield name, striped, w, controls[w], bare, extra, fills, peak
    assert next(rows, None) is None


def associative(plan):
    count = FIELDS*len(root_offsets())
    for striped in (False, True):
        trace = reuse.trace_for(plan, striped)
        for ways in WAYS:
            capacity = ways*8192
            reserved = capacity-count
            # Round down to whole multiples of 512 sectors for the compressed replay.
            def data(space):
                return sum(reuse.lru.compressed(trace, 512, space//512))

            control = (445.390625 if striped or ways == 12 else 360.140625)-176
            bare = data(capacity)
            fills = count*(1+REQUESTS//(reserved+1))
            yield "fully", striped, ways, int(control*SECTORS), bare, data(reserved)-bare, fills, count


def study():
    plan, critical, _, _ = reuse.make_plan(8, False)
    gain = reuse.gain_for(plan, critical)
    margins = {}
    print("Index, striped, ways, max roots/set, control, bare, extra data, root fills (MiB),"
          " full and quarter margins (us)")
    for name, striped, ways, control, bare, extra, fills, peak in [*associative(plan), *indexed()]:
        assert extra >= 0 and fills >= 1430
        raw = reuse.margin(gain, [bare], [control])
        full, quarter = (reuse.margin(gain, [bare, extra, fills], [control], f) for f in (1, .25))
        margins[name, striped, ways] = raw, full, quarter
        parts = (176+control/SECTORS, 176+bare/SECTORS, extra/SECTORS, fills/SECTORS)
        print(name, int(striped), ways, peak, *(round(x, 6) for x in (*parts, full, quarter)))
    for name in MAPS:
        for ways, expected in zip(WAYS, BARE_MARGIN[name], strict=True):
            observed = min(margins[name, s, ways][0] for s in (False, True))
            assert abs(observed-expected) < .000501, (name, ways, observed, expected)
    worst = min(min(full, quarter) for _, full, quarter in margins.values())
    print("Minimum margin, saving before diagnostic (us)", worst, worst+reuse.HURDLE)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    study()
