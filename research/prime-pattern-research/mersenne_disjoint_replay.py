"""Paced, temporary 8M vs 9M captures, with a separate OpenCL Marin referee."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from time import monotonic

from mersenne_checkpoint_replay import endpoints, publish, restore, save_point
from mersenne_guarded_replay import (ARCHIVE, EXPONENT, RACE, SOURCE, TOOLS, build_split,
                                    check_host, digest, run_worker, validate)

SEEDS = {
    17527: "a87e64e43cb85876dd28675a0371b5e887fba4edbdc30535dcf28f87030862bc",
    19575: "bb1232b241fdcd2370f5ebaf5369f5c847a670526d7cb2024b4a8d9ce7b5930d",
}
MARIN = RACE / "planar-limbs-compact-checked-read"


def stage_inputs(folder, start):
    path = SOURCE / f"checked-{start:09}.json"
    assert digest(path) == SEEDS[start]
    record = json.loads(path.read_bytes())
    assert record["step"] == start and record["source_sha256"] == TOOLS[9][1]
    for key, src, dest in zip(("x", "d"), endpoints(SOURCE, start), endpoints(folder, start), strict=True):
        subprocess.run(["/bin/cp", "-c", src, dest], check=True)
        assert digest(dest) == record["hashes"][key]


def batches(text):
    return [(int(n), float(ms)/1000) for n, ms in
            re.findall(r"^ARITHMETIC 1 (\d+) ([.0-9]+)$", text, re.M)]


def timings(log, size, start):
    control, = re.finditer(r"^CONTROL BEGIN\n(.*?)^CONTROL END ([.0-9]+)\n", log, re.M | re.S)
    unsplit = batches(control[1])
    assert [n for n, _ in unsplit] == [8]*8
    compare, = re.findall(r"^CONTROL COMPARE ([.0-9]+)$", log, re.M)
    sample, = re.finditer(r"^CAPTURE (\d+) ([.0-9]+)$", log, re.M)
    assert int(sample[1]) == start + 10
    assert (control.start() < sample.start()) == (start == 19575)
    live = log[:control.start()] + log[control.end():]
    active, corrections, recoveries = validate(live, size, True, start)
    split = batches(live)[:9]
    assert sum(n for n, _ in split) == 64
    return dict(active=active, corrections=corrections, recoveries=recoveries,
                control=float(control[2])+float(compare), capture=float(sample[2])/1000,
                split=sum(t for _, t in split), unsplit=sum(t for _, t in unsplit))


def metal(root, binary, size, start):
    root.mkdir()
    folder = root / "pending"
    folder.mkdir()
    stage_inputs(folder, start)
    end = start + 128
    sample = start + 10
    check_host()
    begin = monotonic()
    log = run_worker([binary, folder, "advance", "portable", str(start), "2"], folder, limit=80)
    report = timings(log, size, start)
    before = monotonic()
    registers = []
    for path in endpoints(folder, end):
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
            registers.append(hashlib.file_digest(stream, "sha256").hexdigest())
    raw = folder / f"segment-{sample}.bin"
    point = save_point(folder, EXPONENT, sample, raw.read_bytes())
    link = publish(folder, EXPONENT, 10, start, end, SEEDS[start], registers, {sample: point})
    committed = monotonic()
    step, receipt, data, _ = restore(root, EXPONENT, 10, start, [end], [sample], SEEDS[start])
    finish = monotonic()
    assert step == end and receipt == link
    assert [hashlib.sha256(b).hexdigest() for b in data] == registers
    report.update(wall=finish-begin, adjusted=finish-begin-report["control"],
                  commit=committed-before, reopen=finish-committed)
    print(start, size, {key: round(value, 6) for key, value in report.items()}, flush=True)
    print("x,d,point", *registers, point, flush=True)
    return report, registers, point


def build_referee(folder):
    """Keep two OpenCL registers. Reconstruct D separately on the CPU after exit."""
    source = MARIN / "fused.cpp"
    header = MARIN / "marin/engine_gpu.h"
    assert digest(source) == "f4d5f7c610e973bbab1c679243b0bde8b8155060bc4e8029c11bb4b57db8b7cf"
    assert digest(header) == "94efc8816c3801d7450431a75a9867efd183917264518f0db5f88ba1262fc30d"
    assert digest(header.parent / "scaled-weights.h") == "5fecaf8ae73576421ce50d87b3643b563e768f42a6944490bf9712cadae57274"
    assert digest(header.parent / "ibdwt.h") == "238f7b378c6999755df06c898f81ef5407c838565bcfe79735e82ef3e1f3a497"
    assert digest(header.parent / "ocl.h") == "11b5c54add9bb16dbf5f88ed3338891dc934b2dda2f775a30f2db5cbbe04aa96"
    assert digest(MARIN / "marin/ocl/kernel.h") == "0d34f0caaf41df0c41b045138bef76549c9b7bc58f806122a4d3f5468e8ca394"
    assert digest(RACE / "device.h") == "56c20309d7633c64aeb92cc6edd7783b9f9ed1c92d997b2daebfec178d0876af"
    code = header.read_text()
    assert code.count("reg_count != 4") == 2
    code = code.replace("reg_count != 4", "reg_count != 2")
    # The standard low-memory root writer uses the original 3n offsets.
    # Retain the archived 3n/2 root layout and its matching uploader.
    begin = code.index("if (_reg_count <= 3)", code.index("_gpu->create_kernels();"))
    end = code.index("// Original/default Marin root generation", begin)
    code = code[:begin] + "{\n" + code[end:]
    (folder / "marin").mkdir()
    (folder / "marin/engine_gpu.h").write_text(code)
    probe = folder / "series.cpp"
    probe.write_text(source.read_text().split("Big near_half_input()")[0] + r"""
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const unsigned start = std::stoul(argv[1]);
    if (start != 17527 && start != 19575) return 2;
    engine_gpu_flat gpu(exponent, 2, 0, false);
    const Big seed = read_value("segment-" + std::to_string(start) + ".bin");
    upload(gpu, 0, seed);
    expect(gpu, 0, seed, "restored residue");
    unsigned step = start;
    for (unsigned span : {10, 54, 64}) {
        gpu.series(0, 1, span, 1, 1, true);
        step += span;
        const Big x = read_reg(gpu, 0);
        if (x <= 0 || x >= (Big(1) << exponent)-1) return 3;
        save("segment-" + std::to_string(step) + ".bin", x);
    }
    std::puts("PASS independent squares");
}
""")
    include = RACE.parent / "balanced/include"
    binary = folder / "series"
    subprocess.run(["clang++", "-std=c++20", "-O3", "-DGPU", "-DCL_SILENCE_DEPRECATION",
                    "-I", folder, "-I", MARIN / "marin", "-I", RACE, "-I", RACE.parent,
                    "-I", include, "-I", include / "marin", "-isystem", "/opt/homebrew/opt/gmp/include",
                    probe, "-L/opt/homebrew/opt/gmp/lib", "-lgmpxx", "-lgmp", "-framework", "OpenCL",
                    "-o", binary], cwd=folder, check=True, timeout=60)
    return binary


def referee(folder, start, registers, point):
    import gmpy2 as g

    folder.mkdir()
    binary = build_referee(folder)
    stage_inputs(folder, start)
    check_host()
    begin = monotonic()
    log = run_worker([binary, str(start)], folder, limit=90)
    assert "[GPU memory plan] regs=2" in log
    assert [s for s in log.splitlines() if s.startswith("PASS ")] == [
        "PASS restored residue", "PASS independent squares"]
    assert sum(n for n, _ in batches(log)) == 128
    assert digest(endpoints(folder, start+10)[0]) == point
    assert digest(endpoints(folder, start+128)[0]) == registers[0]
    check_host()
    modulus = (g.mpz(1) << EXPONENT)-1
    product = g.mpz.from_bytes(endpoints(folder, start)[1].read_bytes(), "big")
    for step in (start+64, start+128):
        x = g.mpz.from_bytes(endpoints(folder, step)[0].read_bytes(), "big")
        value = product*x
        product = (value >> EXPONENT) + (value & modulus)
        if product >= modulus:
            product -= modulus
        del value
        check_host()
    assert hashlib.sha256(product.to_bytes((EXPONENT+7)//8, "big")).hexdigest() == registers[1]
    print("independent Marin + GMP match", start, round(monotonic()-begin, 6),
          "x,d,point", *registers, point, flush=True)


def experiment(base, seed, marin):
    binaries = {}
    for size in (8, 9):
        folder = base / str(size)
        folder.mkdir()
        binaries[size] = build_split(folder, size, compare=True)
    reports = {8: [], 9: []}
    for start, order in [(17527, (8, 9)), (19575, (9, 8))]:
        if seed and start != seed:
            continue
        trials = []
        for size in order:
            trial = metal(base / f"{start}-{size}", binaries[size], size, start)
            trials.append(trial)
            reports[size].append(trial[0])
        assert trials[0][1:] == trials[1][1:]
        for key in ("wall", "adjusted", "active"):
            print(start, key, "saved", 1-reports[8][-1][key]/reports[9][-1][key], flush=True)
        if marin:
            referee(base / f"marin-{start}", start, *trials[0][1:])
    for key in ("wall", "adjusted", "active", "split", "unsplit"):
        small, large = (sum(row[key] for row in reports[s]) for s in (8, 9))
        print("pooled", key, small, large, "saved", 1-small/large, "speedup", large/small)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=SEEDS, help="limit the comparison to one input")
    parser.add_argument("--marin", action="store_true", help="include the OpenCL referee for each pair")
    options = parser.parse_args()
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with tempfile.TemporaryDirectory() as tmp:
            experiment(Path(tmp).resolve(), options.seed, options.marin)
