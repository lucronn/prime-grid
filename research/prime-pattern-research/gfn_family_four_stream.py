"""Check and time deeper host masks for the 159-start fourth-power screen."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from struct import iter_unpack, pack, unpack
from subprocess import PIPE, run
from sys import byteorder
from tempfile import TemporaryDirectory
from typing import NamedTuple

import numpy as np

import gfn_family_four_roots as roots
from gfn_family_four_stream_check import reference

wave = roots.wave
WIDTH = wave.gate.WIDTH
BLOCKS = 16
CUTOFFS = (13, 16, 18, 20, 22)
AUDIT, PILOT, COMPLETE, MASK_ONLY = range(4)
WARM = 3 << 57


class Result(NamedTuple):
    kept: int
    positions: bytes
    probes: int
    hits: bytes
    mask: bytes
    setup: np.ndarray
    gate: np.ndarray
    full: np.ndarray


def build(folder):
    data = wave.configuration(0).payload()
    assert wave.manifest(data) == wave.PRIMARY
    for name, body in wave.headers(data, fast=True).items():
        (folder/name).write_text(body)
    return wave.graph.build(folder)


def invoke(binary, plan, schedule):
    request = plan+b"".join(pack("<QIII", *row) for row in schedule)
    process = run([binary], cwd=binary.parent, input=request, stdout=PIPE,
                  check=True, timeout=180)
    stream = BytesIO(process.stdout)
    matched = {}
    counts = {}
    for row in schedule:
        start, blocks, bits, mode, kept, used, probes, hits = unpack("<8Q", stream.read(64))
        assert row == (start, blocks, bits, mode)
        setup, gate, full = np.array(unpack("<6d", stream.read(48))).reshape(3, 2)
        assert 0 <= used <= kept <= blocks*WIDTH and hits <= probes
        assert (setup >= 0).all() and (gate > 0).all() and (full >= gate).all()
        positions = stream.read(8*used)
        triples = stream.read(16*hits)
        assert len(positions) == 8*used and len(triples) == 16*hits
        if mode != MASK_ONLY:
            values = np.frombuffer(positions, dtype="<u8")
            assert start <= values[0] and values[-1] < start+blocks*WIDTH
            assert (values[:-1] < values[1:]).all()
            outcome = positions, probes, triples
            assert matched.setdefault((start, blocks, mode), outcome) == outcome
            key = start, blocks, bits or 13
            assert counts.setdefault(key, kept) == kept
        length = blocks*WIDTH//8 if bits and mode in (AUDIT, MASK_ONLY) else 0
        mask = stream.read(length)
        assert len(mask) == length
        yield Result(kept, positions, probes, triples, mask, setup, gate, full)
    assert not stream.read()


def matches(result, mask, positions):
    return (result.mask == mask and result.kept == int.from_bytes(mask, "little").bit_count()
            and list(np.frombuffer(result.positions, dtype="<u8")) == positions)


def controls(binary, plan, x, y):
    high = roots.windows(32)[0][1]
    shallow = wave.reference.SHALLOW
    windows = [(wave.gate.FIRST, 1), (wave.gate.LAST-WIDTH, 1),
               (wave.gate.TRANSITIONS[0]-37, 2), (wave.gate.TRANSITIONS[1]-7811, 2),
               (high+13, BLOCKS), (shallow, 1)]
    tasks = [(t, n, b, AUDIT) for t, n in windows for b in (0, *CUTOFFS)]
    tasks.extend((shallow, 1, b, COMPLETE) for b in (0, *CUTOFFS))
    expected_hits = wave.reference.shallow(x, y)
    assert len(expected_hits) == 461
    digest = sha256()
    for (start, blocks, bits, mode), result in zip(tasks, invoke(binary, plan, tasks), strict=True):
        if mode == COMPLETE:
            assert sorted(iter_unpack("<QII", result.hits)) == expected_hits
        elif bits:
            mask, passed = reference(start, blocks, bits)
            assert matches(result, mask, passed)
            assert not matches(result, bytes([mask[0]^1])+mask[1:], passed)
            assert not matches(result, mask, passed[1:])
            digest.update(mask)
            digest.update(result.positions)
    print("Independent masks, damaged controls, shallow hits per arm, digest",
          len(windows)*len(CUTOFFS), 2*len(windows)*len(CUTOFFS), len(expected_hits), digest.hexdigest())


def panel(index):
    draws = [(b+2, t, first) for b, t, first in roots.windows(index)]
    assert len(draws) == 16 and set(b for b, _, _ in draws) == set(range(73, 86))
    assert all((1+(t << 24)).bit_length() == b and t % (1 << 22) == 0 for b, t, _ in draws)
    return draws


def pilot(binary, plan):
    arms = (0, *CUTOFFS)
    tasks = [(WARM, BLOCKS, b, PILOT) for b in arms]
    for i, (_, start, _) in enumerate(panel(32)):
        k = i % len(arms)
        order = arms[k:]+arms[:k]
        tasks.extend((start, BLOCKS, b, PILOT) for b in order+order[::-1])
    times = defaultdict(lambda: np.zeros(2))
    setup = {}
    counts = defaultdict(int)
    for (start, _, b, _), result in zip(tasks, invoke(binary, plan, tasks), strict=True):
        if start == WARM:
            setup[b] = result.setup
        else:
            times[b] += result.gate
            counts[b] += result.kept
    for b in arms:
        print("Pilot arm, Euler calls per sweep, setup CPU/wall, gate CPU/wall",
              b, counts[b]//2, *setup[b], *times[b])
    assert counts[0] == counts[13] and all(counts[a] > counts[b] for a, b in zip(CUTOFFS, CUTOFFS[1:]))
    choice = min(CUTOFFS, key=lambda b: times[b][0])
    print("Selected cutoff bits", choice)
    return choice


def compare(binary, plan, index, choice):
    tasks = [(WARM, 1, b, COMPLETE) for b in (0, choice)]
    starts = panel(index)
    for _, t, first in starts:
        order = (choice, 0) if first else (0, choice)
        tasks.extend((t, BLOCKS, b, COMPLETE) for b in order+order[::-1])
    times = defaultdict(lambda: np.zeros((2, 4)))
    counts = np.zeros(5, dtype=np.int64)
    digest = sha256()
    for (t, _, b, _), result in zip(tasks, invoke(binary, plan, tasks), strict=True):
        if t == WARM:
            if b:
                setup = result.setup
            continue
        arm = int(b != 0)
        times[t][arm] += np.concatenate((result.gate, result.full))
        counts[arm] += result.kept
        if not arm:
            counts[2:] += len(result.positions)//8, result.probes, len(result.hits)//16
            digest.update(result.positions)
            digest.update(result.hits)
    assert (counts % 2 == 0).all() and counts[0] >= counts[1] >= counts[2] > 0
    print("Panel, setup CPU/wall, positions per sweep, two Euler counts, passes, probes, hits",
          index, *setup, len(starts)*WIDTH*BLOCKS, *(counts//2))
    print("Paired digest", digest.hexdigest())
    paired = np.stack([times[t] for _, t, _ in starts])
    print("Faster windows, gate CPU/wall, full CPU/wall", *(paired[:, 1] < paired[:, 0]).sum(axis=0))
    totals = paired.sum(axis=0)
    totals[1] += np.tile(setup, 2)
    for b, row in zip((0, choice), totals, strict=True):
        print("Arm, charged gate CPU/wall, full CPU/wall", b, *row)
    print("Charged savings %", *(100*(1-totals[1]/totals[0])))
    return totals, counts//2, times


def benchmark(binary, plan, choice):
    totals = np.zeros((2, 4))
    counts = np.zeros(5, dtype=np.int64)
    by_width = defaultdict(lambda: np.zeros((2, 4)))
    improved = True
    for index in (33, 34):
        measured, cases, pairs = compare(binary, plan, index, choice)
        improved &= bool((measured[1, 2:] < measured[0, 2:]).all())
        totals += measured
        counts += cases
        for width, start, _ in panel(index):
            by_width[width] += pairs[start]
    print("Pooled counts", *counts)
    print("Euler calls saved %", 100*(1-counts[1]/counts[0]))
    for width, (control, new) in sorted(by_width.items()):
        print("Width and full savings % CPU/wall before setup", width, *(100*(1-new[2:]/control[2:])))
    old, new = totals
    print("Both panels improved on both clocks", improved)
    print("Pooled gate CPU/wall, complete CPU/wall savings %", *(100*(1-new/old)))
    print("Pricing arguments --ratio", new[2]/old[2], "--gate-ratio", new[0]/old[0],
          "--share", old[0]/old[2])


def large_masks(binary, plan, choice):
    tasks = [(t, 512, choice, MASK_ONLY) for _, t, _ in panel(33)]
    clocks = []
    kept = 0
    for i, result in enumerate(invoke(binary, plan, tasks)):
        if i == 0:
            # Check window endpoints without repeating the expensive join.
            t = tasks[i][0]
            for block in (0, 511):
                mask, _ = reference(t+block*WIDTH, 1, choice)
                offset = block*(WIDTH//8)
                assert result.mask[offset:offset+len(mask)] == mask
            print("Mask bytes, one-time setup CPU/wall", len(result.mask), *result.setup)
        clocks.append(result.gate)
        kept += int.from_bytes(result.mask, "little").bit_count()
    print("Full windows, positions, survivors, mean and max mask ms CPU/wall",
          len(tasks), len(tasks) << 22, kept, *(1000*np.mean(clocks, axis=0)), *(1000*np.max(clocks, axis=0)))


def main():
    if not __debug__ or byteorder != "little":
        raise RuntimeError("Use a little-endian host with checks enabled")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--pilot-only", action="store_true")
    cli.add_argument("--fixed", type=int, choices=CUTOFFS, help="replay a frozen cutoff")
    args = cli.parse_args()
    starts = [t for i in (32, 33, 34) for _, t, _ in panel(i)]
    assert len(set(starts)) == 48 and WARM not in starts
    assert set(starts).isdisjoint(t for i in range(32) for _, t, _ in roots.windows(i))
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, x, y = build(folder)
        source = Path(__file__).with_suffix(".cpp").read_text()
        checked = roots.compile_host(folder, "checked", source)
        controls(checked, plan, x, y)
        binary = roots.compile_host(folder, "stream", source, sanitize=False)
        choice = args.fixed or pilot(binary, plan)
        if not args.pilot_only:
            print("Frozen sieve width", choice)
            benchmark(binary, plan, choice)
            large_masks(binary, plan, choice)


if __name__ == "__main__":
    main()
