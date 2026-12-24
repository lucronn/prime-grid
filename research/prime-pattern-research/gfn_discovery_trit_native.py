"""Stage and inspect matched Turing carry probes. No kernel is launched."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_discovery_float_native as native

ROOT = Path(__file__).resolve().parent
HEADER = "gfn_discovery_trit_native.cuh"
BINARY = ("base", "short", "straight")
TERNARY = ("uniform", "weighted")
CASES = (484, 538)
TRITS = (1, 3, 9)
PAIRS = tuple(product((0, 1), repeat=2))
PROBES = tuple(f"{d}/{arm}" for d in CASES for arm in BINARY + TERNARY)


def trit_plan(base):
    import gfn_discovery_trit_coset as trial
    from gfn_discovery_trit_coset_host import bank
    from gfn_dither_device import initializer

    fields = tuple(q for q in trial.VARIABLE if base % q == 0) + trial.EXTRA
    text = ""
    for a in TRITS:
        data = bank(base, a, trial, fields)
        values = iter(data.tolist())

        def row(size):
            return initializer(next(values) for _ in range(size))

        def matrix(rows, cols):
            return initializer(row(cols) for _ in range(rows))

        order = (row(17), matrix(6, 12), row(6), matrix(12, 6), row(12), matrix(6, 3), row(4))
        assert not list(values)
        text += f"template<> TRIT_INLINE constexpr Plan parameters<{a}>() {{\n"
        text += "    return " + initializer(order) + ";\n}\n"
    return text


def stage(root):
    from gfn_discovery_compact_lift import implementation
    from gfn_discovery_float_carry_work import CONTROL
    from gfn_discovery_parity_kernel import kernel, ring
    from gfn_discovery_trit_coset import first, second

    for plan in (first(), second()):
        for arm in BINARY + TERNARY:
            folder = root / str(plan.d) / arm
            folder.mkdir(parents=True)
            if arm in BINARY:
                _, header, constants = implementation(plan, arm)
                (folder / kernel.CARRY).write_text(header)
                (folder / kernel.PLAN).write_text(constants)
                (folder / "gfn_pair_transform.cuh").write_text(
                    "namespace pair_transform { struct Bank; constexpr int size=1<<21, fields=11; }")
                source = f"#include <{kernel.CARRY}>\nusing direct::S; using direct::U;\n"
                source += ring() + CONTROL.replace("void probe", "__launch_bounds__(512, 2) void probe")
                for a in (1, 3):
                    source += (f"template __global__ void probe<{a}>"
                               "(U*,const uint16_t*,const uint8_t*,uint8_t*);\n")
            else:
                (folder / HEADER).write_bytes((ROOT / HEADER).read_bytes())
                (folder / "trit_plan.h").write_text(trit_plan(plan.radix))
                source = f'#include "{HEADER}"\nnamespace trit {{\n'
                for a in TRITS:
                    for left, right in PAIRS:
                        args = f"{a},{left},{right},{int(arm == 'weighted')}"
                        source += (f"template __global__ void probe<{args}>"
                                   "(U*,const uint16_t*,const S*);\n")
                source += "}\n"
            (folder / "square.cu").write_text(source)
    print("Input map", native.fingerprint(root, PROBES))


# Exercise the same two functions and the same packet exchange as the CUDA source.
# The fixture is row-major, with the 18th word holding the midpoint draw.
HOST = r"""
#include "gfn_discovery_trit_native.cuh"
using namespace trit;

template<int A, bool Left, bool Right, bool Weighted>
void replay(const U* src, U* out, const S* weights, int corrupt) {
    constexpr int pitch = 4096;
    Exchange state;
    for (int row = 0; row < 2; ++row) {
        const U* end = src + 18*((row*pitch-1+2*pitch) % (2*pitch));
        auto x = recover<A, Left>(end, 1, end[17]);
        state.put(33*row, seed(x.packet, row == 0 && !corrupt));
    }
    for (int t = 0; t < 128; ++t) {
        for (int row = 0; row < 2; ++row) {
            Projection x[32];
            const int flip = t & 1;
            for (int col = 0; col < 32; ++col) {
                const int index = row*pitch + t*32 + col;
                const U* current = src + 18*index;
                x[col] = recover<A, Left>(current, 1, current[17]);
                state.put(slot(row, col, flip)+1-flip, x[col].packet);
                for (int j = 12; j < 17; ++j) out[17*index+j] = current[j];
            }
            for (int col = 0; col < 32; ++col) {
                const int index = row*pitch + t*32 + col;
                const Packet prev = state.get(slot(row, col, flip)+flip);
                emit<A, Right, Weighted>(x[col], prev, out+17*index, 1, weights, col);
            }
        }
    }
}
"""


def replay(plan, rng, folder):
    import ctypes
    import numpy as np
    import gfn_discovery_trit_coset as trial
    from gfn_discovery_trit_coset_host import SIZE, WORD, fixture, reference

    base = plan.radix
    (folder / "trit_plan.h").write_text(trit_plan(base))
    variants = tuple(product(TRITS, PAIRS, (0, 1)))
    source = HOST
    for i, (a, (left, right), weighted) in enumerate(variants):
        source += (f'extern "C" void check{i}(const U* in, U* out, const S* w, int fault) {{\n'
                   f"    replay<{a},{left},{right},{weighted}>(in,out,w,fault);\n}}\n")
    path = folder / f"host{plan.d}.so"
    run(["clang++", "-std=c++20", "-O3", "-fPIC", "-shared", "-fsanitize=undefined",
         "-fsanitize-trap=undefined", "-I", ROOT, "-I", folder, "-x", "c++", "-", "-o", path],
        check=True, text=True, input=source)
    lib = ctypes.CDLL(str(path))
    cap = 15 * trial.N * base**3 // 2
    assert SIZE == 8192
    cube = [rng.randint(-cap, cap) for _ in range(SIZE)]
    draws = [2*rng.randrange(trial.DRAW)+1 for _ in cube]
    fields, x, d = fixture(base, cube, draws, trial)
    primes = fields + trial.RIGHT
    # Noncanonical inputs alter k by a multiple of S. Carry that difference
    # through d=(c-Hk)/S in the exact reference as well.
    shift = [0] * SIZE
    for i in range(SIZE):
        for j, q in enumerate(primes):
            if rng.getrandbits(1):
                delta = -1 if x[i, j] > 0 else 1
                x[i, j] += delta*q
                if j < 12:
                    shift[i] += delta
    d = [u-v for u, v in zip(d, trial.apply_h(shift, base), strict=True)]
    gain = np.array([[pow(base, i, q) for q in trial.EXTRA] for i in range(8)], dtype=np.int64)
    weights = np.array([[trial.center(trial.R*int(v), q) for v in row]
                        for q, row in zip(trial.EXTRA, gain.T, strict=True)], dtype=np.int32)
    references = {}
    for a in TRITS:
        raw = reference(base, a, trial, fields, x, d)
        scaled = raw.copy()
        scaled[:, 5:12] = raw[:, 5:12] * np.tile(gain, (SIZE//8, 1)) % trial.EXTRA
        assert np.all(raw[1:8, 5:12] != scaled[1:8, 5:12])
        references[a, 0], references[a, 1] = raw, scaled

    output = np.empty((SIZE, 17), dtype=np.int32)
    for i, (a, pair, weighted) in enumerate(variants):
        func = getattr(lib, f"check{i}")
        func.argtypes = [WORD, WORD, WORD, ctypes.c_int]
        func.restype = None
        want = references[a, weighted]
        output.fill(0)
        func(x, output, weights, 0)
        assert np.all(abs(output.astype(np.int64)) < primes)
        assert np.array_equal(output % primes, want), (a, pair, weighted)
        func(x, output, weights, 1)
        assert np.any(output[0] % primes != want[0])
        assert np.array_equal(output[1:] % primes, want[1:])
    print("Input, variants, verified words, wrap faults", plan.d, len(variants),
          len(variants)*output.size, len(variants))


def host():
    from gfn_discovery_trit_coset import first, second

    rng = Random(20261223216)
    with TemporaryDirectory() as tmp:
        for plan in (first(), second()):
            replay(plan, rng, Path(tmp))


def routes(code, trit):
    """Return bootstrap paths, repeated tile and final adjustment for a converged warp."""
    from gfn_discovery_direct_paths import target, visit
    from gfn_skip_counts import opcode

    if trit:
        last, = [i for i, line in enumerate(code) if opcode(line) == "EXIT"]
        assert code[last] == "EXIT" and code[last-1].startswith("@P0 BRA ")
        start = target(code[last-1])
        assert not any(opcode(line).startswith(("CALL", "BRA", "JMP")) for line in code[start:last-1])
        loop = list(range(start, last))
        final = [last]
    else:
        back, = [i for i, line in enumerate(code) if opcode(line) == "BRA.U"]
        start = target(code[back])
        last, = [i for i, line in enumerate(code[:back]) if opcode(line) == "EXIT"]
        assert code[last] == "@!P0 EXIT" and code[back].startswith("@!P0 BRA.U")
        loop = visit(code, start, last, []) + list(range(last, back+1))
        final = []
    forks = [i for i, s in enumerate(code[:start]) if s.startswith("@") and opcode(s) == "BRA"]
    assert len(forks) == (1 if trit else 2)
    assert all(code[target(code[i])] == "BSYNC B0" for i in forks)
    seed = visit(code, 0, start, [])
    skip = visit(code, 0, start, [forks[0]])
    assert sum(opcode(code[i]) == "SHFL.IDX" for i in seed) == (0 if trit else 6)
    assert all(sum(opcode(code[i]) == "BAR.SYNC" for i in path) == 1 for path in (seed, skip))
    # The final binary iteration exits before the loop increment.
    tail = [] if trit else list(range(last+1, back+1))
    return seed, skip, loop, final, tail


def profiles(root, probe):
    from collections import Counter
    import re
    import numpy as np
    from gfn_skip_counts import opcode

    folder = root / probe
    arm = folder.name
    trit = arm in TERNARY
    bodies, table = native.listing(folder, 12 if trit else 2)
    grouped = {}
    for name, code in bodies.items():
        regs, stack, shared = native.resources(folder, name)
        assert regs <= 64 and not stack and shared == (12672 if trit else 12736)
        assert not any(opcode(s).startswith(("LDL", "STL")) for s in code)
        a = int(re.search(r"ILi(\d+)E", name)[1])
        bits = re.findall(r"Lb([01])E", name)
        assert bits[2:] == (["1" if arm == "weighted" else "0"] if trit else [])
        pair = "".join(bits[:2])
        seed, skip, loop, final, tail = routes(code, trit)
        ops = Counter(opcode(code[i]) for i in loop)
        assert ops["STG.E.SYS"] == ops["LDG.E.SYS"] == (17 if trit else 11)
        assert ops["LDG.E.U16.SYS"] == 1 and ops["SHFL.IDX"] == int(not trit)
        assert ops["STS.128"] == ops["STS.64"] == ops["LDS.U.128"] == ops["LDS.U.64"] == 1
        if trit:
            for path, loads in ((seed, 12), (skip, 0)):
                assert sum(opcode(code[i]).startswith("LDG.") for i in path) == (
                    loads + int(loads > 0) + 7 * (arm == "weighted"))

        def count(path):
            spacing = sum(table[name][i][0] for i in path)
            waits = sum(bool(table[name][i][1]) for i in path)
            wide = sum(opcode(code[i]).startswith(("IMAD.WIDE", "IMAD.HI")) for i in path)
            return np.array([len(path), spacing, waits, wide])

        active = count(loop)
        total = 65536*active + 32*count(seed) + 480*count(skip) + 512*(count(final) - count(tail))
        grouped.setdefault(pair, {})[a] = (regs, active, total)
    assert len(grouped) == (4 if trit else 1)
    for pair, entries in sorted(grouped.items()):
        assert set(entries) == (set(TRITS) if trit else {1, 3})
        regs, active, total = zip(*entries.values())
        print(probe, pair or "--", "regs", min(regs), max(regs),
              "loop", np.min(active, axis=0), np.max(active, axis=0),
              "mean/warp incl. seam", np.min(total, axis=0)/65536, np.max(total, axis=0)/65536)
    return grouped


def inspect(root):
    import numpy as np
    np.set_printoptions(precision=4)
    with TemporaryDirectory() as tmp:
        stage(Path(tmp))
        assert native.fingerprint(Path(tmp), PROBES) == native.fingerprint(root, PROBES)
    digest = sha256()
    for probe in PROBES:
        image = (root / probe / "square.cubin").read_bytes()
        digest.update(sha256(image).digest())
    print("Ordered cubins", digest.hexdigest())
    for d in CASES:
        data = {arm: profiles(root, f"{d}/{arm}") for arm in BINARY + TERNARY}
        for arm in TERNARY:
            best = np.min([x[2] for ref in BINARY for x in data[ref][""].values()], axis=0)
            direct = np.max([x[2] for x in data[arm]["00"].values()], axis=0)
            print(d, arm, "direct per bit vs separate binary minima %",
                  100*(1-direct/(np.log2(3)*best)))


def main():
    parser = ArgumentParser()
    parser.add_argument("mode", choices=("host", "stage", "build", "inspect"))
    parser.add_argument("directory", type=Path, nargs="?")
    parser.add_argument("--toolkit", type=Path)
    args = parser.parse_args()
    if args.mode == "host":
        host()
        return
    if args.directory is None:
        parser.error("supply a working directory")
    root = args.directory.resolve()
    if args.mode == "stage":
        stage(root)
    elif args.mode == "build":
        if args.toolkit is None:
            parser.error("supply the CUDA toolkit directory")
        native.build(root, args.toolkit.resolve(), PROBES)
    else:
        inspect(root)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    main()
