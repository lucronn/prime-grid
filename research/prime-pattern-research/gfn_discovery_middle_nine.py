"""Test a compact shared transpose with four 256-thread middle blocks per SM."""

from argparse import ArgumentParser
from array import array
from contextlib import redirect_stdout
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


MODES = ("skipped", "shared_negate", "shared_both")
ADDITIONAL = ("xor", "skipped_negate", "shared")


def choices(case, additional=False):
    if additional:
        return ADDITIONAL if case == "484" else ("skipped_negate",)
    return MODES if case == "484" else ("skipped",)


NINE = """
// Each half of a row pair has 64 vector positions. Column seven
// fills the unused slots in the other seven strips and slot 63.
struct ScalarSlot {
    int group, cell;
};

PAIR_INLINE int strip_slot(int c, int h) {
    const int j = c&7;
    return (9*j+h*(1+((j+1)&8)))&63;
}

template<int Stride>
PAIR_INLINE ScalarSlot scalar_slot(int lane, int i, int mask) {
    static_assert(Stride==256 || Stride==1);
    const int index = i^mask;
    if constexpr (Stride==256) {
        const int logical = outer_lane(lane);
        const int h = 4*(index&1)+(logical>>6);
        const int base = 128*(index>>1)+8*(logical&8);
        return {base+strip_slot(logical,h),(logical>>4)&3};
    }
    const int h = (lane>>2)&7;
    const int j = i&7;
    const int offset = j==7 ? ((9*h-1)&63) : 9*j+h;
    return {128*(lane>>5)+8*(index&8)+offset,lane&3};
}

PAIR_INLINE int vector_slot(int lane, int i, int mask) {
    const int h = ((lane>>2)&4)+((i^mask)>>2);
    return 128*(lane>>5)+8*(lane&8)+strip_slot(lane,h);
}
"""


def variant(data, mode):
    from gfn_discovery_middle_reuse import variant as reuse
    from gfn_discovery_parity_kernel import rounded
    from gfn_discovery_signed_branch import variant as signed
    from gfn_five_sources import _replace
    from gfn_ring_alternative import MIDDLE
    from gfn_warp_vector import TILE

    if mode not in MODES + ADDITIONAL:
        raise ValueError("Unknown middle choice")
    if mode == "xor":
        result = signed(data, "skipped")
        text = result[rounded.LAYOUT]
        first = text.index("struct alignas(16) TileWord")
        last = text.index("template<int Stride>\nPAIR_INLINE int column_slot", first)
        text = text[:first]+TILE+text[last:]
    else:
        result = signed(data, mode) if mode in ("skipped", "shared") else reuse(data, mode)
        text = _replace(result[rounded.LAYOUT], MIDDLE, NINE)
    text = _replace(text, "TileWord scratch[1088]", "TileWord scratch[1024]")
    result[rounded.LAYOUT] = _replace(text, "__launch_bounds__(256,3) middle",
                                     "__launch_bounds__(256,4) middle")
    segment = "gfn_discovery_parity_segment.cuh"
    if segment in result:
        result[segment] = _replace(result[segment], "kernels::middle, 256, 3, 0", "kernels::middle, 256, 4, 0")
    return result


def replay(mode):
    from gfn_discovery_parity_chain import compile_staged, stage as stage_chain
    from gfn_discovery_parity_kernel import sources
    from gfn_five_sources import _replace

    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        stage_chain(folder, variant(sources(), mode))
        path = folder/"octet_host.hpp"
        host = path.read_text()
        assert "detail::store_middle<From>" in host and "detail::load_middle<To>" in host
        path.write_text(_replace(host, "TileWord scratch[1088]", "TileWord scratch[1024]"))
        compile_staged(folder)


def addresses(source):
    from gfn_discovery_middle_nine_map import inverse_slot
    from gfn_ring_alternative import HOST, ENUMERATE

    def helper(name):
        start = source.index("PAIR_INLINE int "+name+"(")
        return source[start:source.index("}", start)+1]

    program = HOST+"\n".join(helper(k) for k in ("outer_lane", "forward_mask", "inverse_mask"))
    assert source.count(NINE) == 1
    program += NINE+ENUMERATE[ENUMERATE.index("template<int Stride>"):]
    program = program.replace("    column_addresses<false>();", "").replace("    column_addresses<true>();", "")
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"addresses"
        run(["clang++", "-std=c++17", "-O2", "-fsanitize=undefined", "-fno-sanitize-recover=all",
             "-x", "c++", "-", "-o", binary], input=program, text=True, check=True, timeout=20)
        values = array("H", run([binary], check=True, capture_output=True, timeout=10).stdout)
    assert len(values) == 8*4096
    it = iter(values)
    for stride, phase in ((256, 0), (16, 1), (16, 0), (1, 1),
                          (1, 2), (16, 0), (16, 2), (256, 0)):
        for lane in range(256):
            logical = lane
            if stride == 256 and bool(lane & 8) != bool(lane & 32):
                logical ^= 40
            group, column = divmod(logical, stride)
            mask = 0
            if phase == 1:
                mask = 4*((group & 2) if stride == 1 else group % 4)
            if phase == 2 and stride != 1:
                mask = 8*(group % 2)
            for digit in range(16):
                address = next(it)
                assert address < 4096
                assert inverse_slot(address) == (16*group+(digit ^ mask))*stride+column
    print("Compiled shared addresses matched", len(values))


def stage(root, write, case, additional=False):
    from gfn_discovery_parity_kernel import rounded
    from gfn_discovery_terminal_native import stage_cases

    with TemporaryDirectory() as tmp:
        with redirect_stdout(None):
            stage_cases(Path(tmp), True, choices(case, additional), variant)
        for mode in choices(case, additional):
            name = case+"_"+mode
            origin, target = Path(tmp)/name/"parity", root/name/"parity"
            if write:
                target.mkdir(parents=True)
            for src in origin.iterdir():
                dest = target/src.name
                if write:
                    dest.write_bytes(src.read_bytes())
                assert dest.read_bytes() == src.read_bytes()
            text = (target/rounded.LAYOUT).read_text()
            segment = (target/"gfn_discovery_parity_segment.cuh").read_text()
            assert segment.count("kernels::middle, 256, 4, 0") == 1
            if mode == "skipped":
                addresses(text)
            assert text.count(NINE) == int(mode != "xor") and text.count("TileWord scratch[1024]") == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all layout checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "check"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--case", choices=("484", "538"), default="484")
    parser.add_argument("--additional", action="store_true")
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "build":
        from gfn_discovery_parity_native import build

        for choice in choices(args.case, args.additional):
            print(args.case, choice, flush=True)
            build(args.root/(args.case+"_"+choice), args.toolkit, arms=("parity",))
    else:
        stage(args.root, args.action == "stage", args.case, args.additional)
