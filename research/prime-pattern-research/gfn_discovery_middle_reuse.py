"""Compare root reuse in the 4,096-point transform with the K boundary fixed."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import gfn_discovery_parity_native as native


CASES = ("484", "538")
PARENTS = ("skipped", "shared")
LAYOUTS = ("negate", "restrict", "both", "pad")
MODES = tuple(f"{parent}_{layout}" for parent in PARENTS for layout in LAYOUTS)
IMAGES = {
    ("484", "skipped_negate"): "122a1c2d49e18078b0db0cef43c5dd750075488de3fab8c368b2e52deebabe9d",
    ("484", "skipped_restrict"): "3596c3a1c858bb62dca8f60a71c8516290ff9fe4e0b36d2c8694f275b80838db",
    ("484", "skipped_both"): "d9f70bab520a286a7b016480ca08478d670dd935249bb53619d73b987d025189",
    ("484", "skipped_pad"): "d6927b2f933446a06f970ed4725dab4a6c959f1efec6ccceff9cc62c9c49eecd",
    ("484", "shared_negate"): "1a47277b85e71c52f7abf0e957b2cc5e5bf4300fad92da318e22eb173eaa0342",
    ("484", "shared_restrict"): "17eb405fdee8588c5be6bc5658b9b6ff54331338f980a04d1d6d9e6665850d41",
    ("484", "shared_both"): "b9be5ce02e38c1b309f03369e22e6e897d2225fed87df39584f077ac6c928ba1",
    ("484", "shared_pad"): "5b5a1002b34d859764314614f73c08e1867efdf254f1be51bb980f7e56467a41",
    ("538", "skipped_negate"): "ec862d9c5e3e34fd51a522d59fc40309273102a84c34f2406cdbfae1e6a4c2b4",
    ("538", "skipped_restrict"): "c83b48c4a89b1dd352fe9187031ae73030dac39285c4485a983fde0bf026bf91",
    ("538", "skipped_both"): "4ca1ff7ec0670efe760720cb4dcfeb160461d79baaf9058edece7d679fb22ca8",
    ("538", "skipped_pad"): "056a6a0311551de9786dc6b719919156bf231dea2cee84b84b40ef6aecac4261",
    ("538", "shared_negate"): "0d30705cd10d28ddb57253388b9912868772af834944d0a036790732cd51f68a",
    ("538", "shared_restrict"): "bc8a0709aa031079149145ad4d79e6fecc5d3091812c4ab9102790328dcaaa10",
    ("538", "shared_both"): "fe943417ad37c0c5bf9d2e0a49f13e31548cfdd7eb576b68c371808c2e6bd3f1",
    ("538", "shared_pad"): "8eb2ef4778df3b895df1d0fb0d54ca2b39a1cf9b71230cf958005763350f7bc9",
}


def variant(data, mode):
    from gfn_discovery_middle_pad import layout as padded
    from gfn_discovery_parity_kernel import rounded
    from gfn_discovery_signed_branch import variant as baseline
    from gfn_five_sources import _replace

    parent, layout = mode.split("_")
    assert parent in PARENTS and layout in LAYOUTS
    result = baseline(data, parent)
    header = result[rounded.LAYOUT]
    assert "out[0] = {S(q),-S(q)};" in header
    assert "bank->first[0] = out[0];" in header
    assert "const S q = table->first[0].value;" in header
    if layout in ("negate", "both"):
        for pointer in ("table", "w"):
            value = pointer+"->first[0].quotient"
            header = _replace(header, f"const S nq = {value};",
                              f"const S nq = Base>=512 ? -q : {value};")
    if layout in ("restrict", "both"):
        header = _replace(header, "middle(U* data, const Bank* roots)",
                          "middle(U* data, const Bank* __restrict__ roots)")
    if layout == "pad":
        header = padded(header)
    result[rounded.LAYOUT] = header
    return result


def stage(root, write):
    from gfn_discovery_terminal_native import CASES as prior_cases, stage_cases

    assert CASES == prior_cases
    stage_cases(root, write, MODES, variant)
    # Full GPU launchers validate disjoint allocations. The arithmetic
    # replay instead allocates its two typed banks and work image on the host.
    for case in CASES:
        for mode in MODES:
            folder = root/(case+"_"+mode)/"parity"
            segment = (folder/"gfn_discovery_parity_segment.cuh").read_text()
            assert "region(engine.roots, pair_transform::fields)" in segment
            assert "region(engine.work, pair_transform::words)" in segment
            assert "overlapping parity buffers" in segment


def build(root, toolkit):
    for case in CASES:
        for mode in MODES:
            print(case, mode, flush=True)
            native.build(root/(case+"_"+mode), toolkit, arms=("parity",))


def check_fields(root):
    """Exercise the actual root initializer with every permitted field prime."""
    from subprocess import run
    from gfn_discovery_parity_grid import PRIMES
    from gfn_pair_connected import COMPILER

    assert len(set(PRIMES)) == 64 and 0 < min(PRIMES) <= max(PRIMES) < 2**31
    source = r"""
#include <cassert>
#include <chrono>
#include <cstdio>
#include "gfn_pair_transform.cuh"
int main() {
    using namespace pair_transform;
    using Clock = std::chrono::steady_clock;
    std::vector<Bank> bank(1);
    const U fields_to_check[] = {FIELD_LIST};
    double total = 0;
    for (U q : fields_to_check) {
        detail::make_roots(bank.data(), q);
        const Root header = bank[0].first[0];
        assert(header.value == S(q) && header.quotient == -S(q));
        const auto begin = Clock::now();
        detail::pack_inverse(bank.data());
        total += std::chrono::duration<double>(Clock::now()-begin).count();
        for (int row = 0; row < 512; ++row) {
            const Root first = bank[0].first[detail::packet_start+16*row];
            assert(first.value == S(q) && first.quotient == -S(q));
        }
    }
    std::printf("64 header pairs and 32768 packet headers passed, repeat pack ms/11 fields %.6f\n",
                total*11000/64);
}
"""
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"fields.cpp"
        path.write_text(source.replace("FIELD_LIST", ",".join(map(str, PRIMES))))
        folder = root/"484_skipped_pad"/"parity"
        exe = path.with_suffix("")
        run([*COMPILER, "-I", folder, path, "-o", exe], check=True, timeout=45)
        run([exe], check=True, timeout=60)


def packet_path(body):
    """Check the active lanes and every shared read of the one packet."""
    tid, = [x.split()[1].rstrip(",") for x in body if x.endswith(", SR_TID.X")]
    test = body.index(f"ISETP.GT.AND P1, PT, {tid}, 0x7, PT")
    load = body.index("@!P1 LDG.E.128.SYS R36, [R36+0x22280]")
    store, = [i for i, x in enumerate(body) if x.startswith("@!P1 STS.128 ")]
    address = re.fullmatch(r"@!P1 STS.128 \[(R\d+)\+0x100\], R36", body[store])[1]
    assert f"@!P1 IMAD {address}, {tid}, 0x110, RZ" in body[load:store]
    assert test < load < store < body.index("BAR.SYNC 0x0")
    assert not any("P1," in x for x in body[test+1:store])
    last = max(i for i, x in enumerate(body) if x == "BAR.SYNC 0x0")
    offsets = [int(x.split("[")[1][:-1], 16) for x in body[last:]
               if x.startswith("LDS.U.128 ") and "[0x" in x]
    assert sorted(offsets) == [256+272*i for i in range(8)]


def requests(body, mode):
    """Return pre-cache root sectors and logical root bytes per eight-warp block."""
    from gfn_skip_counts import opcode
    from gfn_skip_root_stalls import LOAD_BYTES

    assert not any(opcode(x).startswith(("BRA", "CALL", "LDL", "STL")) for x in body)
    padded = mode.endswith("_pad")
    restricted = mode.endswith(("_restrict", "_both"))
    constant = [x for x in body if opcode(x).startswith("ULDC")]
    assert constant == ["ULDC.64 UR4, c[0x0][0x168]"]*restricted
    if padded:
        packet_path(body)
    ops = [x for x in body if opcode(x).startswith("LDG.")]
    full = [x for x in ops if not x.startswith("@")]
    assert len(ops)-len(full) == int(padded)
    widths = Counter()
    twins = Counter()
    for line in full:
        op = opcode(line).replace(".CONSTANT", "").replace(".U.", ".")
        width = LOAD_BYTES[op]
        widths[width] += 1
        if width == 16:
            twins[line.split()[-1]] += 1
    # The data image contributes sixteen scalar loads. The three deep
    # planes are the only remaining full-warp, lane-private reads.
    deep = [x for x in full if x.endswith(("+0xb3380]", "+0x133380]", "+0x1b3380]"))]
    assert len(deep) == 3 and all(opcode(x) in ("LDG.E.SYS", "LDG.E.CONSTANT.SYS") for x in deep)
    assert sum(x.endswith("+0x22230]") for x in full) == 1
    extra_word = sum(x.endswith("+0x2000c]") for x in full)
    negative_reads = sum(x.endswith("+0x4]") for x in full)
    assert extra_word == int(mode == "shared")
    assert negative_reads == (3 if mode in PARENTS or padded else 0)
    assert twins.total() == 28-4*restricted-7*padded
    assert twins.total()-len(twins) == 4-4*restricted-2*padded
    # One single root per run, one unit root, and either a 64-bit
    # q/-q pair or a scalar q. Padding serves the last run from scratch.
    paired_header = mode in PARENTS or mode.endswith("_restrict")
    assert widths[8] == (4-padded)+1+paired_header
    assert widths[4] == 16+len(deep)+extra_word+negative_reads+(not paired_header)
    lane_bytes = sum(width*count for width, count in widths.items())-16*4
    sectors = len(full)-16-len(deep)+4*len(deep)
    return 8*sectors+4*padded, 256*lane_bytes+128*padded


def read_trial(folder, mode, pin):
    from gfn_discovery_middle_native import profile
    from gfn_discovery_parity_work import trial_costs
    from gfn_discovery_torus_native import verify_digest

    digest = verify_digest(folder, pin)
    code, times = native.inspect(folder, expected_digest=digest)
    kernels = {}
    for block in (folder/"assembly.txt").read_text().split("Function : ")[1:]:
        name = block.split()[0]
        if "middle" in name:
            continue
        words = re.findall(r"/\* 0x([0-9a-f]{16}) \*/", block)
        key = "compare" if "compare" in name else name
        kernels[key] = sha256("".join(words).encode()).digest()
    assert len(kernels) == 7
    middle, = [name for name in code if "middle" in name]
    registers = int(re.search(rf"Function {middle}:\s+REG:(\d+)", (folder/"resource.txt").read_text())[1])
    body = code[middle]
    cost = profile(body, times[middle])[:3]
    visits = body.index("EXIT")+1
    assert visits == cost[0]
    traffic = requests(body[:visits], mode)
    # Only K supplies the exterior and both multipliers of the cooperative boundary.
    table = trial_costs(folder, code, times)[0] if mode == "skipped" else None
    return kernels, table, (registers, cost, traffic)


def compare(table, rows):
    from gfn_discovery_parity_work import percent, slice_work

    passed = []
    for mode, (registers, cost, traffic) in rows.items():
        qualifies = traffic[0] < rows["skipped"][2][0]
        print(mode, "registers, warp metrics, sectors and bytes/block", registers, cost, traffic)
        for length in (1537, 1584):
            reductions = []
            for kind in ("sum", "peak"):
                baseline = slice_work(table, length, kind)
                shared = slice_work(table, length, kind, middle=rows["shared"][1])
                current = slice_work(table, length, kind, middle=cost)
                reductions.extend(percent(baseline, current))
                beats_baseline = all(x < y for x, y in zip(current, baseline, strict=True))
                beats_shared = current[1] < shared[1] or current[2] < shared[2]
                qualifies = qualifies and beats_baseline and beats_shared
            print(length, "sum and peak reductions (%)", *reductions)
        if qualifies:
            passed.append(mode)
    return passed


def audit(root, archive):
    import gfn_discovery_signed_branch as branch
    from gfn_discovery_centered_native import BINARIES

    with redirect_stdout(None):
        stage(root, False)
        branch.stage_cases(archive, False, PARENTS, branch.variant)
    pins = {**BINARIES, **branch.IMAGES, **IMAGES}
    reference = None
    for case in CASES:
        rows = {}
        exterior = {}
        control = None
        for mode in PARENTS+MODES:
            source = archive if mode in PARENTS else root
            folder = source/(case+"_"+mode)/"parity"
            with redirect_stdout(None):
                other, table, rows[mode] = read_trial(folder, mode, pins[case, mode])
            if mode == "skipped":
                control = table
            parent = mode.split("_")[0]
            assert exterior.setdefault(parent, other) == other
        assert control is not None
        print(case, "both parents and eight variants validated")
        if reference is None:
            reference = control, rows
        assert reference == (control, rows)
    winners = compare(control, rows)
    print("Pass on both plans", winners)
    return winners


def main():
    if not __debug__:
        raise RuntimeError("Enable the kernel and source checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit", "physical"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    parser.add_argument("--archive", type=Path, help="original K and shared-offset trials")
    args = parser.parse_args()
    if args.action == "stage":
        stage(args.root, True)
    elif args.action == "build":
        build(args.root, args.toolkit)
    else:
        if not args.archive:
            parser.error("--archive is required for native or physical checks")
        winners = audit(args.root, args.archive)
        check_fields(args.root)
        if args.action == "physical":
            from gfn_discovery_signed_cross import physical

            for mode in winners:
                with TemporaryDirectory() as tmp:
                    physical(Path(tmp), "skipped", mode, middle_variant=variant)


if __name__ == "__main__":
    main()
