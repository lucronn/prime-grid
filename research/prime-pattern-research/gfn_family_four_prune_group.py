"""Replay the 96-ladder join on the trimmed grid and compare three complete screens."""

from argparse import ArgumentParser
from array import array
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from struct import pack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

import gfn_family_four_prune as prune
import gfn_family_four_roots as roots
from gfn_five_sources import _replace


wave = roots.wave
SIDE = 2448
BANDS = (
    (36, 635_958, "4b68f7e7d687ac77e002234ac7126102ad62ad31c2a2ff33d36e6ba331ca8e75"),
    (40, 1_259_254, "b4211f203f24270aef963a85ab0fcbc9b7082294c58ab752e0b36c8575fdd855"),
)
SHARED = 32388 - 4*(wave.graph.SIDE-SIDE)


def compact(plan, axes, live):
    x, y, _ = prune.choose(live)
    chosen = list(x), list(y)
    assert len(x) == len(y) == SIDE
    words = np.frombuffer(plan, dtype="<u4")
    old = wave.graph.SIDE
    start = 82+6+1672+699
    terms = words[start:start+2*old].reshape(2, old)
    values = words[start+2*old:start+4*old].reshape(2, old)
    assert np.array_equal(values, axes)
    tags = []
    for group, original, retained in zip(terms, values, chosen, strict=True):
        indices = original.searchsorted(retained)
        assert np.array_equal(original[indices], retained) and np.all(indices[1:] > indices[:-1])
        tags.append(group[indices])
    # All offsets inside the product and conversion arrays stay valid.
    result = (words[:start].tobytes()+np.array(tags, dtype="<u4").tobytes()
              +np.array(chosen, dtype="<u4").tobytes()+words[start+4*old:].tobytes())
    assert len(result) == len(plan)-16*(old-SIDE) == 79076
    print("Compact plan length, shared, digest", len(result), SHARED, sha256(result).hexdigest())
    return result, chosen


def sources(folder):
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    files = wave.headers(data, fast=True)
    original = files[wave.HEADER_WAVE.name]
    grouped = roots.grouped(original, 82708)
    trimmed = _replace(grouped, "side = 2675", f"side = {SIDE}")
    trimmed = _replace(trimmed, "sizeof(Plan)==82708", "sizeof(Plan)==79076")
    trimmed = _replace(trimmed, "sizeof(Table)==32388", f"sizeof(Table)=={SHARED}")
    files[roots.SOURCE.name] = roots.SOURCE.read_text()
    files[wave.HEADER_WAVE.name] = trimmed
    for name, source in (("baseline", original), ("full", grouped)):
        prefix = (f"namespace {name} {{\nusing four_wave::inverse128;\n"
                  "using four_wave::tag;\nusing four_wave::confirm;")
        files[name+".cuh"] = _replace(source, "namespace four_wave {", prefix)
    for name, body in files.items():
        (folder/name).write_text(body)
    roots.device_check(folder, shared=SHARED)


def high_panels():
    seen = sorted(start for panel in range(32) for _, start, _ in roots.windows(panel))
    assert len(seen) == 32*16 and all(b-a >= wave.gate.WIDTH for a, b in zip(seen, seen[1:]))
    return [(panel, start, first) for panel in range(28, 32)
            for _, start, first in roots.windows(panel)]


def verify(folder, plan, chosen, panels):
    binary = roots.compile_host(folder, "check_trim", wave.HOST.read_text())
    primes = wave.progression_primes(1 << 24, (1 << 40)-1)
    positions = [q >> 24 for q in primes if q > 1 << 32]
    assert len(positions) == 4858
    starts = [wave.reference.SHALLOW, *(t for _, t, _ in panels)]
    request = (plan+pack("<I", len(positions))+array("Q", positions).tobytes()
               +wave.positive_control(chosen[0][0])+pack("<I", len(starts))
               +array("Q", starts).tobytes())
    result = run([binary], input=request, cwd=folder, stdout=PIPE, check=True, timeout=50)
    stream = BytesIO(result.stdout)
    wave.check_census(stream, positions, side=SIDE, expected_bands=BANDS)
    probes = wave.check_windows(stream, starts, *chosen, shallow_hits=397)
    assert not stream.read(1)
    print("Reduced replay bytes, digest", len(result.stdout), sha256(result.stdout).hexdigest())
    return probes


def three_arm_timer():
    """Use the existing masked timer and add a full-sized grouped control."""
    source = roots.TIMER.read_text()
    source = _replace(source, '#include "baseline.cuh"', '#include "baseline.cuh"\n#include "full.cuh"')
    source = _replace(source, "static four_wave::Plan grouped;",
                      "static four_wave::Plan grouped;\nstatic full::Plan untrimmed;")
    source = _replace(source, "arm<=1", "arm<=2")
    source = _replace(source, "    if (arm) {", "    if (arm==2) {")
    branch = source[source.index("    if (arm==2) {"):source.index("    } else {")]
    full = branch.replace("arm==2", "arm==1").replace("four_wave::", "full::")
    full = full.replace("&grouped", "&untrimmed")
    source = _replace(source, "    } else {", "    } else "+full.lstrip()+"    } else {")
    return _replace(source, "    const auto rows = four_gate::mask_rows();",
                    "    require(std::fread(&untrimmed,sizeof(untrimmed),1,stdin)==1);\n"
                    "    const auto rows = four_gate::mask_rows();")


def schedule(panels):
    for arm in range(3):
        yield -1, 3 << 57, arm
    for index, (panel, start, first) in enumerate(panels):
        sequence = [(index+j) % 3 for j in range(3)]
        if bool(first) ^ (panel >= 30):
            sequence.reverse()
        for arm in sequence+sequence[::-1]:
            yield panel, start, arm


def time_windows(folder, payload, panels, probes):
    binary = roots.compile_host(folder, "timed", three_arm_timer(), sanitize=False)
    order = list(schedule(panels))
    request = payload+b"".join(pack("<QI", t, arm) for _, t, arm in order)
    result = run([binary], input=request, cwd=folder, stdout=PIPE, check=True, timeout=55)
    lines = iter(result.stdout.decode().splitlines())
    print("Load and setup CPU / elapsed", next(lines))
    expected = {t: wave.passing(t, 24) for t in {t for _, t, _ in order}}
    calls = {}
    times = np.zeros((len(panels), 3, 2), dtype=np.int64)
    rows = {t: i for i, (_, t, _) in enumerate(panels)}
    visits = np.zeros((len(panels), 3), dtype=np.int32)
    for (panel, start, arm), line in zip(order, lines, strict=True):
        fields = line.split()
        masked, used, checks = map(int, fields[2:5])
        count, passed = expected[start]
        assert (masked, used) == (count, len(passed)) and list(map(int, fields[5:])) == passed
        if panel < 0:
            continue
        assert calls.setdefault((start, arm != 2), checks) == checks
        if arm == 2:
            assert probes[start] == checks
        i = rows[start]
        times[i, arm] += [round(float(t)*1e9) for t in fields[:2]]
        visits[i, arm] += 1
    assert np.all(visits == 2) and np.all(times > 0)
    assert all(calls[t, False] <= calls[t, True] for t in rows)
    print("Passes, probes full and reduced", sum(len(expected[t][1]) for t in rows),
          *(sum(calls[t, size] for t in rows) for size in (True, False)))
    widths = np.array([(1+(t << 24)).bit_length() for _, t, _ in panels])
    assert set(widths) == set(range(73, 86))
    for index, label in enumerate(("CPU", "elapsed")):
        clocks = times[:, :, index]
        parts = clocks.reshape(4, 16, 3).sum(axis=1)
        halves = parts.reshape(2, 2, 3).sum(axis=1)
        bands = np.stack([clocks[widths == w].sum(axis=0) for w in range(73, 86)])
        total = clocks.sum(axis=0)
        print(label, "panel ns", parts.tolist())
        print(label, "totals ns", total.tolist())
        for base, new in ((0, 1), (0, 2), (1, 2)):
            by_width = bands[:, new]/bands[:, base]
            worst = by_width.argmax()
            print(label, "arms, half ratios, pooled, wins, max panel and width, worst width ns",
                  base, new, *(halves[:, new]/halves[:, base]), total[new]/total[base],
                  (clocks[:, new] < clocks[:, base]).sum(), (parts[:, new]/parts[:, base]).max(),
                  by_width[worst], worst+73, bands[worst].tolist())


def main(folder, path):
    start = process_time()
    base, x, y = wave.graph.build(folder)
    grouped, _, _ = roots.build(base)
    live = prune.load(path, "<u8", prune.REFERENCE[40][2])
    trimmed, chosen = compact(grouped, (x, y), live)
    print("Selection and construction CPU", process_time()-start)
    sources(folder)
    panels = high_panels()
    probes = verify(folder, trimmed, chosen, panels)
    time_windows(folder, base+trimmed+grouped, panels, probes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all replay checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Released 40-bit survivor inventory")
    with TemporaryDirectory() as work:
        main(Path(work), parser.parse_args().live)
