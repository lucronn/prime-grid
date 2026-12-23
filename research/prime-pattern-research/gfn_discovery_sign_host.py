"""Time three complete screen paths on the same six authenticated host windows."""

from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

import gfn_complete_screen as complete
from gfn_discovery_sign_price import host_source


ROOT = Path(__file__).resolve().parent


def headers(folder):
    # Reuse the measured mask, reference screen, output limits and linked probe.
    source = (ROOT/"gfn_complete_screen.cpp").read_text()
    source = source[:source.index("void benchmark(")]+"} // namespace\n"
    for old, new in (
        ('#include "gfn_group_seeds.h"', '#include "signed_wave.h"'),
        ("template<bool Plant=false>", "template<bool Plant=false, class Hash=Index>"),
        ("const Index index(k,data.params);", "const Hash index(k,data.params);"),
        ("Big injection=0, U limit=capacity)", "Big injection=0, U limit=capacity, Big other=0)"),
        ("if (i < 2) x = i == 0 ? injection : pos.q-injection;",
         "if (i < 2) x = i == 0 ? injection : (other ? other : pos.q-injection);"),
        ("if (i < 3) tag = index.tag(pos.power(injection));",
         "if (!other && i < 3) tag = index.tag(pos.power(injection));"),
    ):
        assert source.count(old) == 1
        source = source.replace(old, new)
    (folder/"matched_screen.h").write_text(source)
    (folder/"reference_euler.h").write_text(
        complete.gate.reference().replace("__clzll", "__builtin_clzll"))
    graph = host_source().split("} // namespace grouped")[0]
    old = "const bool negate = folded ? (value & 1) : right;"
    assert graph.count(old) == 1
    graph = graph.replace(old, "const bool negate = !folded && right;")
    original = (ROOT/"gfn_group_seeds.h").read_text()
    graph += original[original.index("template<bool Diagonal, bool Audit=true>"):]
    (folder/"signed_wave.h").write_text(graph)


def measure(controls_only=False):
    payload, _, _, _, y, _ = complete.setup()
    sizes = []
    for replicate in (False, True):
        windows, fixtures = complete.panels(y[0], replicate)
        sizes.extend(len(passes) for _, passes, _, _ in windows)
        payload += fixtures
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        headers(folder)
        binary = folder/"measure"
        run(["clang++", "-std=c++17", "-O3", "-I", folder, "-I", ROOT,
             ROOT/"gfn_discovery_sign_host.cpp", "-o", binary], timeout=25, check=True)
        command = [binary, "--controls"] if controls_only else [binary]
        output = run(command, input=payload, stdout=-1, timeout=45, check=True).stdout
    if controls_only:
        assert len(output.splitlines()) == 6
        print(output.decode(), end="")
        return
    times = np.zeros((6, 6, 3))
    work = {}
    for row in output.decode().splitlines():
        r, w, arm, seconds, passes, walked, checks, hits = row.split()
        r, w, arm = int(r), int(w), int(arm)
        assert int(passes) == sizes[w] and float(seconds) > 0 and not times[r, w, arm]
        times[r, w, arm] = float(seconds)
        counters = int(walked), int(checks), int(hits)
        assert work.setdefault((w, arm), counters) == counters
    assert np.all(times > 0)
    for arm in range(3):
        print("Arm, links, checks, hits per six windows", arm,
              np.sum([work[w, arm] for w in range(6)], axis=0).tolist())
    return times


def report(times):
    per_window = times.sum(axis=0)
    total = per_window.sum(axis=0)
    print("Per-window sums in seconds A B C")
    for row in per_window:
        print(*(f"{v:.9f}" for v in row))
    print("Pooled", *(f"{v:.9f}" for v in total))
    for arm, control in ((2, 0), (2, 1), (1, 0)):
        left = per_window[:, arm]
        right = per_window[:, control]
        panels = [1-left[j:j+3].sum()/right[j:j+3].sum() for j in (0, 3)]
        wins = int((times[:, :, arm] < times[:, :, control]).sum())
        leave_one = 1-(total[arm]-left)/(total[control]-right)
        saving = 1-total[arm]/total[control]
        success = wins >= 24 and min(panels) > 0 and leave_one.min() > 0
        if (arm, control) == (2, 0):
            success = success and saving >= .02
        print("Arms, paired wins, panel deltas, worst deletion, saving, ratio, gate",
              arm, control, wins, *(f"{v:.9f}" for v in
                                   (*panels, leave_one.min(), saving, total[control]/total[arm])),
              bool(success))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser()
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    if args.controls:
        measure(controls_only=True)
    else:
        report(measure())
