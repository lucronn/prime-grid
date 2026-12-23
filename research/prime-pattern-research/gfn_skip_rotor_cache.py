"""Compare raw, relabeled raw and flat held-tile traffic at fixed array bases."""

from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import gfn_skip_rotor as rotor
from gfn_five_sources import _replace


PINS = {
    "one": ("2b94f1fa187dcb0037449458a210e8995581a150226efb6be8477e2ae9286c4f",
            "e5b24df468aa77083f9a736c8358b65f91b97afcdf1917f93922857613e2ebe6"),
    "four": ("c06fdb3f629e2bf02c0fc5cc1b3a7dc4d0d390c0f9b27404624a0abceb5cde5a",
             "f2b97e70410ac7a29e5d5d572599e6ecf4fed6c856a2ee054e818fe8e684be92"),
}


def check_sources():
    for point, pins in PINS.items():
        raw = rotor.held.sources("raw", point)
        flat = rotor.sources("flat", point)
        assert tuple(rotor.held.moved.fingerprint(data) for data in (raw, flat)) == pins
        assert [name for name in raw if raw[name] != flat[name]] == [rotor.held.front.RING]
    for tile in range(128):
        slot = ((tile*rotor.FOUR) & 0xffffffff) >> 30
        assert slot == (3 if tile == 127 else (-tile) % 3)


DRIVER = r"""
int main() {
    check_cache();
    constexpr Layout layout{Plan::records};
    const char* labels[] = {"fully","physical","low","fold","mix"};
    const auto replay = [&](Order order, int half, Index index) {
        check_lifetime(layout);
        const auto c = Boundary{layout,Cache(half*mib/2,index)}.run(order);
        const int extra = use_parity ? (3*tiles+2)*rows : 0;
        assert(c.requests == 6*image+4*mib+rows*(fields+1)+extra);
        return c;
    };
    for (auto order : {Order::phase,Order::striped}) {
        use_parity = false;
        mode = 0;
        const auto prior = replay(order,8,Index::fully);
        const double prior_mib = 176+double(prior.fills+prior.drains)/mib;
        assert(prior_mib == (order==Order::phase ? 360.140625 : 445.390625));
        use_parity = true;
        for (auto index : {Index::fully,Index::low,Index::fold,Index::mix}) {
            for (int half : {9,8,7,6}) {
                if (half==9 && (index!=Index::fully || order!=Order::phase)) continue;
                if (half==7 && index!=Index::fully) continue;
                for (mode=0; mode<3; ++mode) {
                    if (index==Index::fully && mode==1) continue;
                    const auto c = replay(order,half,index);
                    std::printf("%s %s %d %d %d %d %d\n",labels[int(index)],
                                order_name[int(order)],half,mode,c.fills,c.drains,c.merges);
                }
            }
        }
    }
}
"""


def source():
    """Retain the original 32-byte LRU, eviction policy and both legal epoch orders."""
    code = Path(__file__).with_name("gfn_warp_ring.cpp").read_text().split("int main(")[0]
    code = _replace(code, "constexpr int addresses = draw_base+tiles*rows*2;", """
constexpr int parity = draw_base+tiles*rows*2;
constexpr int plane = rows*tiles;
constexpr int addresses = parity+2*plane;
// 0 raw, 1 raw with slots 1 and 2 exchanged, 2 flat.
int mode = 0;
bool use_parity = false;""")
    code = _replace(code, "if (!carried && tile == tiles-1) return tile*sectors+sector;", """
        if (tile==tiles-1 && mode==2) return work_groups+3*sectors+sector;
        if (!carried && tile==tiles-1) return tile*sectors+sector;
        if (mode) return work_groups+sectors*((3-tile%3)%3)+sector;""")
    code = _replace(code, "role == 3 || (!write && role == 0)", "(!write && (role==3 || role==0))")
    # Keep draws and both parity arrays fixed even when slot 3 is unused.
    code = _replace(code, "constexpr int draws = image+3*sectors*group_size;", """
    constexpr int draws = image+4*sectors*group_size;
    if (tag>=parity) return draws+4*mib+(tag-parity);""")
    code = _replace(code, "assert(slot < 3);", "assert(slot < 4);")
    code = _replace(code, "int drains = 0;", "int drains = 0, merges = 0;")
    code = _replace(code, "void touch(int index, bool write)", "void touch(int index, bool write, bool last=false)")
    code = _replace(code, "++counts.requests;", """++counts.requests;
        if (last && lines[index].dirty) ++counts.merges;""")
    code = _replace(code, "    void halo(int tile, int row) {", """
    void read_parity(int tile, int row) {
        // Each of two 16-byte runs shares a sector with the adjacent tile.
        const int pos = (row*tiles+tile)/2;
        cache.touch(parity+pos,false);
        cache.touch(parity+plane/2+pos,false);
    }
    void halo(int tile, int row) {""")
    code = _replace(code, "cache.touch(draw_base+(last*rows+previous)*2+1,false);", """
        if (use_parity) read_parity(last,previous);
        cache.touch(draw_base+(last*rows+previous)*2+1,false);""")
    code = _replace(code, "const bool carried = role == 2 || (write && role == 1);", """
        const bool carried = role == 2 || (write && role == 1);
        if (role==1 && write && use_parity) cache.touch(parity+plane+row*tiles+t,true);""")
    code = _replace(code, "cache.touch(g*group_size+row*fields+j,write);",
                    "cache.touch(g*group_size+row*fields+j,write,write && role==1 && t==tiles-1);")
    code = _replace(code, "if (role == 1 && !write) {", """if (role == 1 && !write) {
            if (use_parity) read_parity(t,row);""")
    return code+DRIVER


def evaluate(output):
    traces = {}
    for line in output.splitlines():
        policy, order, half, mode, fills, drains, merges = line.split()
        traces.setdefault((policy, order, int(half)), {})[int(mode)] = tuple(map(int, (fills, drains, merges)))
    assert len(traces) == 19
    print("Mapping, order, MiB, raw MiB, relabel KiB, extra slot KiB, overall KiB, final raw merges")
    for (policy, order, half), cases in traces.items():
        raw, flat = cases[0], cases[2]
        if policy == "fully":
            assert raw[0] == flat[0] and flat[2] == 0
            # The 4.5 MiB phase run tests an intentionally larger cache.
            assert flat[1]-raw[1] == raw[2] == (22528 if half == 9 else 0)
            swapped = raw
        else:
            swapped = cases[1]
        baseline, control, moved = (sum(c[:2]) for c in (raw, swapped, flat))
        print(policy, order, half/2, baseline/32768, (control-baseline)/32,
              (moved-control)/32, (moved-baseline)/32, raw[2])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all cache checks")
    check_sources()
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"cache"
        run(["clang++", "-std=c++17", "-O3", "-x", "c++", "-", "-o", binary],
            input=source(), text=True, check=True, timeout=20)
        result = run([binary], text=True, stdout=PIPE, check=True, timeout=45)
        evaluate(result.stdout)
