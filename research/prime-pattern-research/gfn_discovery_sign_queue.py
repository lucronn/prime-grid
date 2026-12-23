"""Time complete four-window affine, direct low-tag, and compacted replay screens."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from random import Random
from struct import pack
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import fmpz

import gfn_complete_screen as complete
from gfn_discovery_sign_replay import headers


ROOT = Path(__file__).resolve().parent
WIDTHS = (76, 78, 83, 84)
BLOCK = 8192
PREVIOUS = (527523052675072, 27554068160954368, 702656393867886592, 1026967081730048,
            47858153398632448, 307390663561289728, 1484005172682752, 8505518516748288,
            82072103033618432, 261745066371031040)


def windows(left, right, stress):
    rng = Random(202612219884)
    controls, expected = bytearray(), bytearray()
    for bits in WIDTHS:
        lower = (1 << (bits-25))//BLOCK
        upper = min(1 << (bits-24), 13 << 56)//BLOCK
        first = BLOCK*rng.randrange(lower, upper)
        assert all(abs(first-old) >= BLOCK for old in PREVIOUS)
        if stress:
            controls += pack("<4Q", first, 0, 0, 0)
            continue
        mask = complete.gate.flat(first, 1, BLOCK)
        passes = []
        for i in map(int, np.flatnonzero(mask)):
            k = first+i
            if pow(2, k << 23, 1+(k << 24))==1:
                passes.append(k)
        k = passes[0]
        q = (k << 24)+1
        assert fmpz(q).is_prime()
        root = next(pow(a, k, q) for a in range(2, 256) if pow(a, k << 23, q)==q-1)
        x = root*pow(16*right[0], -1, q) % q
        assert pow(16*x*right[0], 1 << 23, q)==q-1
        controls += pack("<4Q", first, k, x % (1 << 64), x >> 64)
        packed = np.asarray(passes, dtype="<u8").tobytes()
        expected += np.packbits(1-mask, bitorder="little").tobytes()
        expected += pack("<I", len(passes))+packed
        endpoints = bytearray()
        for k in (passes[0], passes[-1]):
            q = (k << 24)+1
            keys = [pow(v, 1 << 23, q) for v in left]
            keys.extend(-pow(16*v, -(1 << 23), q) for v in right)
            assert len(keys)==4800
            for key in keys:
                endpoints += ((key << 87) % q).to_bytes(12, "little")
        expected += endpoints
        print("Bits, first, unstruck, passed, digests", bits, first, int(mask.sum()), len(passes),
              sha256(packed).hexdigest(), sha256(endpoints).hexdigest())
    return controls+expected


def report(output, setup):
    times = np.zeros((6, 4, 3))
    for line in output.decode().splitlines():
        label, *values = line.split()
        if label != "TIME":
            print(line)
            continue
        point = tuple(map(int, values[:3]))
        assert not times[point]
        times[point] = float(values[3])
    assert (times > 0).all()
    totals = times.sum(axis=(0, 1))
    windows = times.sum(axis=0)
    rounds = times.sum(axis=1)
    panels = windows.reshape(2, 2, 3).sum(axis=1)
    print("A B G totals, plus shared setup", totals.round(9).tolist(),
          (totals+setup).round(9).tolist())
    for name, rows in (("Window", windows), ("Round", rounds)):
        print(name, "A B G seconds", rows.round(9).tolist())
    for trial, control in ((2, 0), (2, 1), (1, 0)):
        def gain(rows):
            return 1-rows[..., trial]/rows[..., control]

        wins = int((gain(times) > 0).sum())
        order = np.array([[0, 1, 2], [2, 1, 0], [1, 2, 0], [0, 2, 1], [2, 0, 1], [1, 0, 2]])
        ranks = np.argsort(order, axis=1)[np.add.outer(np.arange(6), np.arange(4)) % 6]
        earlier = ranks[..., trial] < ranks[..., control]
        print("Trial, control, wins, pooled saving, speedup, incl setup", trial, control,
              wins, gain(totals), totals[control]/totals[trial], gain(totals+setup))
        print("Panels, worst deletion window/round, earlier/later", gain(panels).tolist(),
              min(gain(totals-windows)), min(gain(totals-rounds)),
              gain(times[earlier].sum(axis=0)), gain(times[~earlier].sum(axis=0)))
        if (trial, control)==(2, 0):
            passed = (gain(totals)>=.02 and gain(totals+setup)>0 and wins>=16
                      and min(gain(panels))>0 and min(gain(totals-windows))>0
                      and min(gain(totals-rounds))>0)
            print("Primary gate", bool(passed))


def stress_report(output):
    times = np.zeros((2, 2, 2))
    for line in output.decode().splitlines():
        print("Window, round, arm, generations, time", line)
        w, r, arm, _, elapsed = line.split()
        point = (int(w)//3, int(r), int(arm))
        assert not times[point]
        times[point] = float(elapsed)
    assert (times>0).all()
    totals = times.sum(axis=(0, 1))
    windows = times.sum(axis=1)
    wins = int((times[:, :, 1] < times[:, :, 0]).sum())
    gain = 1-windows[:, 1]/windows[:, 0]
    print("A G totals, wins, savings, window savings, stress gate", totals.tolist(), wins,
          1-totals[1]/totals[0], gain.tolist(), bool(min(gain)>0 and wins>=3))


def study(folder, stress):
    start = perf_counter()
    payload, _, _, left, right, prices = complete.setup()
    setup = perf_counter()
    payload += windows(left, right, stress)
    generated = perf_counter()
    headers(folder)
    binary = folder/"queue"
    options = ["-DQUEUE_STRESS"] if stress else []
    run(["clang++", "-std=c++17", "-O3", *options, "-I", folder, "-I", ROOT,
         ROOT/"gfn_discovery_sign_queue.cpp", "-o", binary], check=True, timeout=25)
    print("Shared plan, all setup, fixture, compile", prices[3], setup-start,
          generated-setup, perf_counter()-generated)
    output = run([binary], input=payload, stdout=-1, check=True, timeout=25).stdout
    if stress:
        stress_report(output)
    else:
        report(output, prices[3])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser()
    parser.add_argument("--stress", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        study(Path(temp), args.stress)
