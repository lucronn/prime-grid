"""Replay the full-exponent hash comparison on four held-out wide-graph windows."""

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


ROOT = Path(__file__).resolve().parent
WIDTHS = (75, 77, 81, 82)
BLOCK = 8192


def headers(folder):
    """Use the existing complete screen with a selectable tag and plant-only counter."""
    source = (ROOT/"gfn_complete_screen.cpp").read_text()
    source = source[:source.index("void benchmark(")]+"} // namespace\n"
    for old, new in (
        ("template<bool Plant=false>", "template<bool Plant=false, class Tag=Index>"),
        ("const Index index(k,data.params);", "const Tag index(k,data.params);"),
        ("template<U Arm, bool Audit=false>", "template<U Arm, bool Audit=false, class Tag=Index>"),
        ("assert(probe(k,data,keys,out));", "assert((probe<false,Tag>(k,data,keys,out)));"),
        ("if (i < 3) tag = index.tag(pos.power(injection));",
         "if (i < 2) tag = index.tag(pos.power(x));"),
        ("W walked = 0,", "W alias_checks = 0, walked = 0,"),
        ("++out.checks;", "++out.checks;\n                if constexpr (Plant) "
         "if (i == 2 && j == 0) ++out.alias_checks;"),
    ):
        assert source.count(old) == 1
        source = source.replace(old, new)
    (folder/"replay_screen.h").write_text(source)
    (folder/"reference_euler.h").write_text(
        complete.gate.reference().replace("__clzll", "__builtin_clzll"))


def windows(left, right):
    rng = Random(202612219873)
    controls, expected = bytearray(), bytearray()
    for bits in WIDTHS:
        first = BLOCK*rng.randrange((1 << (bits-25))//BLOCK, (1 << (bits-24))//BLOCK)
        flags = complete.gate.flat(first, 1, BLOCK)
        passes = []
        for i in map(int, np.flatnonzero(flags)):
            k = first+i
            if pow(2, k << 23, (k << 24)+1) == 1:
                passes.append(k)
        k = passes[0]
        q = (k << 24)+1
        assert fmpz(q).is_prime()
        root = next(pow(a, k, q) for a in range(2, 256) if pow(a, k << 23, q) == q-1)
        x = root*pow(16*right[0], -1, q) % q
        assert pow(16*x*right[0], 1 << 23, q) == q-1
        controls += pack("<4Q", first, k, x % (1 << 64), x >> 64)
        packed = np.asarray(passes, dtype="<u8").tobytes()
        expected += np.packbits(1-flags, bitorder="little").tobytes()
        expected += pack("<I", len(passes))+packed
        endpoints = bytearray()
        for k in (passes[0], passes[-1]):
            q = (k << 24)+1
            keys = [pow(v, 1 << 23, q) for v in left]
            keys.extend(-pow(16*v, -(1 << 23), q) for v in right)
            assert len(keys) == 4800
            for key in keys:
                endpoints += ((key << 87) % q).to_bytes(12, "little")
        expected += endpoints
        print("Width, first, unstruck, passes, pass and endpoint digests",
              bits, first, int(flags.sum()), len(passes),
              sha256(packed).hexdigest(), sha256(endpoints).hexdigest())
    return controls+expected


def report(output):
    times = np.zeros((4, 4, 2))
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
    panels = windows.reshape(2, 2, 2).sum(axis=1)

    def gain(rows):
        return 1-rows[..., 1]/rows[..., 0]

    wins = int((gain(times) > 0).sum())
    success = gain(totals) >= .02 and wins >= 11 and min(gain(panels)) > 0
    print("A B totals", totals.round(9).tolist())
    for name, rows in (("Window", windows), ("Round", rounds)):
        omitted = gain(totals-rows)
        success = success and min(omitted) > 0
        print(name, "A B sums", rows.round(9).tolist())
        print(name, "savings, delete-one savings", gain(rows).tolist(), omitted.tolist())
    print("Panels, wins, savings, ratio, passed", gain(panels).tolist(),
          wins, gain(totals), totals[0]/totals[1], bool(success))


def study(folder):
    start = perf_counter()
    payload, _, _, left, right, _ = complete.setup()
    setup = perf_counter()
    payload += windows(left, right)
    generated = perf_counter()
    headers(folder)
    binary = folder/"replay"
    run(["clang++", "-std=c++17", "-O3", "-I", folder, "-I", ROOT,
         ROOT/"gfn_discovery_sign_replay.cpp", "-o", binary], check=True, timeout=25)
    print("Setup, fixture, compile seconds", setup-start, generated-setup, perf_counter()-generated)
    report(run([binary], input=payload, stdout=-1, check=True, timeout=25).stdout)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all correctness checks")
    with TemporaryDirectory() as temp:
        study(Path(temp))
