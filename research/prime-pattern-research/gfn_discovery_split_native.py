"""Compile and audit T4 parity split kernels with two machine listings per binary."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
import re
from struct import pack
from tempfile import TemporaryDirectory

from gfn_discovery_parity_native import build, inspect


MODES = ("skipped", "split", "bounded", "deferred", "shared",
         "tagged", "masked", "packed", "late")
ENCODED = MODES[5:]
IMAGES = {
    ("484", "split"): "cdaaa54408470ba42c9ddc8570648e95da277ff614c4ddb7a11f3a8a65069b7d",
    ("538", "split"): "f5263b30e99e6c9214f5de74efb95a70f716c27f9d5950afa24667fae93d7d02",
    ("484", "bounded"): "a79b4fcda7087c37ba26fa6932f5970836b4eb637c0218470a765f4e87282a50",
    ("484", "deferred"): "e8be6f07e1ad76b97767a0f31a21a52491d2c27233b72c18b7c55675b5fd7eac",
    ("484", "shared"): "9a553edfe07d081b40c2095bb071231de49991e41ccc53d30fea186ca6cd9522",
    ("484", "late"): "00050839e451b638f774b48efa30e03eec852aa35332f81ee91f7a7a28498fb7",
    ("484", "masked"): "89f7f326db153f3c478f529162966d1a73369fd3e0ea94b98d15c4fa7182a32b",
    ("484", "packed"): "ffa1ab3881f56a34a501c6f616ac7444f3e72731b316e6d63796651a8c689358",
    ("484", "tagged"): "e8203e1a7dc342f3d2c7c5d14d6ed07a8e7d6c3495c1eab4526fe2960c3bf359",
    ("538", "late"): "fd6614724b6be75f679797a52a09835a2b535fa4cd60cb432c8109c3ac0ae4f1",
}


def cases():
    for d in ("484", "538"):
        for mode in MODES:
            if mode == "skipped" or (d, mode) in IMAGES:
                yield d, mode


def stage(root, write):
    from gfn_discovery_centered_pair import variant
    from gfn_discovery_split import split, ENCODED as tags
    from gfn_discovery_terminal_native import stage_cases

    def generate(base, mode):
        return variant(base, mode) if mode == "skipped" else split(base, mode)

    assert set(ENCODED) == set(tags)
    with TemporaryDirectory() as tmp:
        with redirect_stdout(None):
            stage_cases(Path(tmp), True, MODES, generate)
        for d, mode in cases():
            name = f"{d}_{mode}"
            folder = root/name/"parity"
            if write:
                folder.mkdir(parents=True)
            for original in (Path(tmp)/name/"parity").iterdir():
                path = folder/original.name
                if write:
                    path.write_bytes(original.read_bytes())
                assert path.read_bytes() == original.read_bytes()


def routes(mode, code):
    """Follow converged warp paths in one internal epoch, excluding grid polls."""
    from gfn_discovery_direct_paths import target, visit

    if mode == "shared":
        jumps = {"I":[94,756,775], "F":[94,756,1363], "idleI":[94,756,775,1363],
                 "C":[100], "idleC":[96], "seed":[], "skip":[105],
                 "N":[94,775,1646], "idleN":[94,745]}
        header, start, end = 19, 85, 2042
    elif mode in ENCODED:
        header, dispatch = {"tagged":(25,95), "late":(8,81),
                            "masked":(9,82), "packed":(9,82)}[mode]
        start = target(code[header+1])
        end = target(code[dispatch+6])+1
        wide = target(code[dispatch])+8
        regular = dispatch+3
        bootstrap = target(code[regular])
        jumps = {"I":[dispatch], "F":[dispatch,wide], "idleI":[dispatch,wide+2],
                 "C":[regular,bootstrap+3], "seed":[regular], "skip":[regular,bootstrap+8],
                 "idleC":[dispatch+6], "N":[], "idleN":[dispatch+6]}
    else:
        # The loaded high byte selects carry or narrow. Bootstrap has one seed warp.
        header, dispatch = (25, 95) if mode == "split" else (9, 82)
        start = target(code[header+1])
        end = target(code[dispatch+5])+1
        wide = target(code[dispatch])+8
        short = target(code[dispatch+3])+2
        jumps = {"I":[dispatch], "F":[dispatch,wide], "idleI":[dispatch,wide+2],
                 "C":[dispatch+9], "idleC":[dispatch+5], "seed":[], "skip":[dispatch+14],
                 "N":[dispatch+3], "idleN":[dispatch+3,short]}
    assert code[end-1] == "BSYNC B0" and target(code[end+7]) == header
    paths = {key: visit(code, start, end, js) for key, js in jumps.items()}
    paths["entry"] = list(range(header))
    paths["entry"] += 130*([header, header+1]+list(range(end, end+3)))
    paths["entry"] += 129*list(range(end+3, end+8))
    assert target(code[header+1]) == start and code[end+2].endswith(' EXIT')
    return paths


def tally(code, times, mode, epochs):
    from gfn_skip_counts import opcode

    paths = routes(mode, code)
    costs = {}
    for key, path in paths.items():
        ops = Counter(opcode(code[i]) for i in path)
        if key in ("N", "I", "F"):
            assert ops["STG.E.SYS"] == 16 and ops["SHFL.BFLY"] == 8
            sync = [code[i] for i in path if opcode(code[i]) == "BAR.SYNC"]
            assert sync == ["BAR.SYNC 0x3, 0x100" if key == "N" else "BAR.SYNC 0x1, 0x200"]
        elif key in ("C", "seed", "skip"):
            assert ops["STG.E.SYS"] == 11 and ops["STG.E.U8.SYS"] == 1
            assert ops["BAR.SYNC"] == int(key != "C")
            assert ops["SHFL.IDX"] == (7 if key == "seed" else 1)
        else:
            assert not ops["STG.E.SYS"] and not ops["BAR.SYNC"]
        costs[key] = (len(path), sum(times[i][0] for i in path), sum(bool(times[i][1]) for i in path))
    totals, peaks = [], []
    for metric in range(3):
        price = {key: val[metric] for key, val in costs.items()}
        total = peak = 40*32*price["entry"]
        for row in epochs:
            blocks = []
            for block, word in enumerate(row):
                tile = word >> 24
                lower = 16*price[("idleI", "F", "I")[word & 3]]
                if block < 8:
                    upper = 8*price["idleN"]+8*price["N" if tile != 255 else "idleN"]
                elif tile == 0:
                    upper = price["seed"]+15*price["skip"]
                else:
                    upper = 16*price["C" if tile < 128 else "idleC"]
                blocks.append(lower+upper)
            total += sum(blocks)
            peak += 40*max(blocks)
        totals.append(total)
        peaks.append(peak)
    return costs, {"sum":tuple(totals), "peak":tuple(peaks)}


def traffic():
    """Reuse the LRU model with a leading empty epoch to align the seam read."""
    from gfn_discovery_parity_retime import cache, seam

    def tile(t):
        return list(range(22*t, 22*t+22)) if 0 <= t < 128 else []

    trace = [([], [], [])]
    for e in range(130):
        inverse = tile(e) if e < 127 else []
        if e == 0:
            inverse += tile(127)
        trace.append((inverse, tile(e-1), tile(e-2)))
    original = cache(seam.move(seam.work.make_plan(10, True)[0]))
    proposed = cache(trace)
    change = [b-a for a, b in zip(original, proposed, strict=True)]
    assert change == [-755088, -663200, -387072, -600064, -387072, -234896]
    print("Data and draw sectors for K, differences at 3, 3.5 and 4 MiB", original, change)


def grid_costs(before, after, poll):
    """One successful grid poll by every block, with no repeated spins."""
    from gfn_discovery_parity_work import percent, slice_work

    def include_poll(table, syncs):
        full = table.copy()
        for metric in ("sum", "peak"):
            full[metric] = tuple(cost+40*syncs*price for cost, price in zip(table[metric], poll, strict=True))
        return full

    for label, control, trial in (("without polling", before, after),
                                  ("one poll", include_poll(before, 141), include_poll(after, 129))):
        visits, spacing, waits = (x-y for x, y in zip(control["sum"], trial["sum"], strict=True))
        assert visits > 0 and spacing > 0 and waits < 0
        print(label, "aggregate margin per boundary", visits, spacing, waits,
              "spacing units per extra wait", round(spacing/-waits, 6))
        if label == "one poll":
            for steps in (1584, 1537):
                for metric in ("sum", "peak"):
                    previous = slice_work(control, steps, metric)
                    proposed = slice_work(trial, steps, metric)
                    print(steps, metric, "one-poll saving %", percent(previous, proposed))


def results(root):
    from gfn_discovery_centered_native import BINARIES
    from gfn_discovery_parity_work import percent, slice_work, trial_costs
    from gfn_discovery_signed_traffic import protocol
    from gfn_discovery_split import audit, words, TABLE
    from gfn_discovery_torus_native import verify_digest

    baseline, profiles = {}, {}
    for d, mode in cases():
        folder = root/f"{d}_{mode}"/"parity"
        old = mode == "skipped"
        digest = verify_digest(folder, BINARIES[d, mode] if old else IMAGES[d, mode])
        with redirect_stdout(None):
            code, times = inspect(folder, expected_digest=digest)
            epochs = words((folder/TABLE).read_text(), 142 if old else 130)
        raw = b"".join(pack("<152I", *row, *([0]*(152-len(row)))) for row in zip(*epochs, strict=True))
        assert (folder/"square.cubin").read_bytes().count(raw) == 1
        # The anonymous namespace containing compare gets a new tag at link time.
        unchanged = {
            re.sub(r"^_ZN62_GLOBAL__N__[0-9a-f]{8}(?=_29_gfn_discovery_parity_trial_cu_)",
                   "_ZN62_GLOBAL__N__", name): (body, times[name])
            for name, body in code.items() if "pipeline" not in name
        }
        assert len(unchanged) == 6
        if old or mode == "late":
            polls = [protocol(body, times[name]) for name, body in code.items() if "pipeline" in name]
            assert len(polls) == 2 and polls[0] == polls[1]
            assert polls[0][1] == (548, 2211, 71)
        if old:
            with redirect_stdout(None):
                control, _ = trial_costs(folder, code, times)
            assert control["sum"] == (85994176, 188872480, 4302208)
            assert control["peak"] == (95080560, 203722280, 4665440)
            baseline[d] = unchanged, control, polls[0]
            continue
        assert baseline[d][0] == unchanged
        audit(epochs, mode in ENCODED)
        before = baseline[d][1]
        for name, body in code.items():
            if "pipeline" not in name:
                continue
            role, counts = tally(body, times[name], mode, epochs)
            assert profiles.setdefault(mode, (role, counts)) == (role, counts)
            if mode == "late":
                assert body[691] == "BAR.SYNC 0x3, 0x100"
                assert body[1307] == "BAR.SYNC 0x2, 0x200"
                assert body[1988] == body[2689] == "BAR.SYNC 0x1, 0x200"
                assert body[2947].endswith("0x82, PT")
                assert polls[0] == baseline[d][2]
        after = dict(before, **counts)
        print(d, mode, "boundary sum, peak", counts["sum"], counts["peak"])
        for steps in (1584, 1537):
            for metric in ("sum", "peak"):
                previous = slice_work(before, steps, metric)
                proposed = slice_work(after, steps, metric)
                delta = percent(previous, proposed)
                print(steps, metric, "saving %", delta)
                if metric == "peak":
                    assert (min(delta) > 0) == (mode == "late")
    print("Late roles", profiles["late"][0])
    _, reference, (_, poll) = baseline["484"]
    grid_costs(reference, dict(reference, **profiles["late"][1]), poll)
    print("Incremental RootTwin sector requests per boundary", (336-224)*4*127)
    traffic()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic and schedule checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "build", "audit"))
    parser.add_argument("root", type=Path)
    parser.add_argument("--toolkit", type=Path, default=Path("/var/tmp/gfn-cuda"))
    args = parser.parse_args()
    if args.action == "build":
        for case, name in cases():
            build(args.root/f"{case}_{name}", args.toolkit, arms=("parity",))
    else:
        stage(args.root, args.action == "stage")
        if args.action == "audit":
            results(args.root)
