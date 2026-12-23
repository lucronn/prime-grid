"""Bounded, paced 9M/guarded-8M replays between two existing reference pairs."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from time import monotonic

from mersenne_proof_power import ARCHIVE, EXPONENT, SHORT

RACE = SHORT / "race"
SOURCE = SHORT / "idle-stream"
REFERENCE = SHORT / "cpu-dwt/checked-15607"
START = 15_479
END = 15_607
TOOLS = {
    9: (SHORT / "scaled/idle-probe", "da6bbd3eb5db33c6fa0a9f364d07c5e8fa52aab1fda43e8c8bd8f76690b108a3"),
    8: (RACE / "parity/product/normal/checked-8m", "a0469012091859a093ac3a4a49e2a1ffbede573d9bffab48b37a0b448c8368ea"),
}
REGISTER = {"x": "", "d": "product-"}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_host():
    if b"AC Power" not in subprocess.check_output(["pmset", "-g", "batt"], timeout=4):
        raise RuntimeError("Power changed during the replay")
    if subprocess.check_output(["sysctl", "-n", "kern.memorystatus_vm_pressure_level"],
                               timeout=4).strip() != b"1":
        raise RuntimeError("Memory pressure during the replay")


def validate(log, size, split, start=START):
    end = start + 128
    expected = ["PASS restored residue", "PASS restored Gerbicz product",
                "PASS cumulative base-3 Gerbicz identity", f"PASS checked segment {start}..{end}"]
    batches = re.findall(r"^ARITHMETIC 1 (\d+) ([.0-9]+)$", log, re.M)
    first = [8, 2] + [8]*6 + [6] if split else [8]*8
    assert [int(n) for n, _ in batches] == first + [8]*8 + [8, 1] + [8]*6 + [7]
    assert f"FFT: {size}M 1:512:{size}:1K:101" in log
    products = re.findall(r"^PRODUCT step=(\d+) x=(\d+) y=(\d+) z=(\d+) diff=(\d+) near_limit=(\d+)$",
                          log, re.M)
    corrections = recoveries = 0
    if size == 8:
        assert [int(row[0]) for row in products] == [start + 64, end]
        q = 2**32 - 17
        for _, x, y, z, diff, near in products:
            a, b, c = int(x), int(y), int(z)
            assert max(a, b, c) < q and (c - a*b) % q == int(diff)
            if int(diff) or int(near) or not (a or b or c):
                expected.insert(-2, "PASS recovered product from GMP")
                recoveries += 1
        stats = re.findall(r"^PARITY corrections=(\d+) near_limit=(\d+)$", log, re.M)
        assert len(stats) == 1 and stats[0][1] == "0"
        corrections = int(stats[0][0])
        assert corrections > 0
    else:
        assert not products
    assert [line for line in log.splitlines() if line.startswith("PASS ")] == expected
    active = sum(float(ms) for _, ms in batches) / 1000
    return active, corrections, recoveries


def durable_pair(folder, expected):
    """Include independent register fingerprints and a synced scratch receipt."""
    hashes = {}
    for name, prefix in REGISTER.items():
        path = folder / f"segment-{prefix}{END}.bin"
        assert path.stat().st_size == (EXPONENT + 7)//8
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
            hashes[name] = hashlib.file_digest(stream, "sha256").hexdigest()
    assert hashes == expected
    with (folder / "checked.json").open("x") as receipt:
        json.dump(dict(step=END, hashes=hashes), receipt)
        receipt.flush()
        os.fsync(receipt.fileno())
    descriptor = os.open(folder, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def metal_source(size):
    """Identify a matching, pinned driver and kernel bundle."""
    product = RACE / "parity/product"
    src = RACE / "checked-prpll/src"
    if size == 8:
        source = product / "normal/worker.cpp"
        bundle = product / "normal/bundle.o"
        assert digest(source) == "164c5485d19569e66d8c24f8708835126677c22908007b28e3229c19014b19fe"
        assert digest(bundle) == "76357f59e2cb5ab4043462dd69d87c218bc207e11a0304436326a3d33a71f081"
        assert digest(product / "field.h") == "f6e2d63ccc5b1f4f971313e0a9521f70d5a80ba2da4187623950989cddde3921"
    else:
        assert size == 9
        source = RACE / "checked-prpll.cpp"
        bundle = src.parent / "build-metal/bundle.o"
        assert digest(source) == "6aff8426b43ea9b6172dfd87e1e5fde9c7b5854bec7d17f081fc25ed87dcbc86"
        assert digest(bundle) == "b0a1354235f6db59e77b2d44c58da6d8f33f16a7caed95bc8c2746f8559b4866"
    return source.read_text(), bundle


def build_split(folder, size=8, *, compare=False):
    """Build a temporary mid-block reader for either pinned Metal worker."""
    code, bundle = metal_source(size)
    old = "            squares(gpu.bufData, block);"
    new = r"""            if (k == start + block) {
                constexpr unsigned offset = ((exponent + 1023) / 1024 - origin) % block;
                static_assert(offset == 10);
                if ((start - origin) % block) throw std::runtime_error("misaligned split");
                squares(gpu.bufData, offset);
                const auto begin = Clock::now();
                auto point = gpu.readData();
                validate(point);
                saveValue(file(start + offset, false), point);
                const double ms = std::chrono::duration<double, std::milli>(Clock::now() - begin).count();
                std::printf("CAPTURE %u %.5f\n", start + offset, ms);
                squares(gpu.bufData, block - offset);
            } else {
                squares(gpu.bufData, block);
            }"""
    if compare:
        # Repeat exactly the first 64 squares with no read in the middle.
        # Keep the checked split output in the live register in either order.
        before = r"""                const bool controlFirst = start == 19575;
                Words controlResult;
                auto controlBlock = [&](bool first) {
                    const auto began = Clock::now();
                    auto input = loadValue(file(start, false));
                    Words result;
                    if (!first) result = gpu.readData();
                    gpu.writeIn(gpu.bufData, input);
                    gpu.queue.finish();
                    std::puts("CONTROL BEGIN");
                    squares(gpu.bufData, block);
                    controlResult = gpu.readData();
                    gpu.writeIn(gpu.bufData, first ? input : result);
                    gpu.queue.finish();
                    const double seconds = std::chrono::duration<double>(Clock::now() - began).count();
                    std::printf("CONTROL END %.9f\n", seconds);
                };
                if (controlFirst) controlBlock(true);
                gpu.queue.finish();
                squares(gpu.bufData, offset);"""
        after = r"""                squares(gpu.bufData, block - offset);
                if (!controlFirst) controlBlock(false);
                const auto checked = Clock::now();
                if (gpu.readData() != controlResult) throw std::runtime_error("changed first block");
                std::printf("CONTROL COMPARE %.9f\n", std::chrono::duration<double>(Clock::now() - checked).count());"""
        new = new.replace("                squares(gpu.bufData, offset);", before)
        new = new.replace("                squares(gpu.bufData, block - offset);", after)
    assert code.count(old) == 1
    return build_metal(folder, code.replace(old, new), bundle)


def build_metal(folder, code, bundle):
    product = RACE / "parity/product"
    src = RACE / "checked-prpll/src"
    translation = folder / "sample.cpp"
    translation.write_text(code)
    objects = [p for p in sorted((src.parent / "build-metal").glob("*.o"))
               if p.name not in ("bundle.o", "main.o")]
    binary = folder / "capture"
    subprocess.run(["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-flto", "-DMETAL_BACKEND",
                    "-I", product, "-I", src, "-I", src / "metal", "-isystem", "/opt/homebrew/include",
                    "-L/opt/homebrew/lib", translation, bundle, *objects, "-lgmpxx", "-lgmp",
                    "-framework", "Metal", "-framework", "Foundation", "-o", binary],
                   cwd=folder, check=True, timeout=45)
    return binary


def verify_split(folder, log):
    """Validate the off-boundary capture by direct GMP arithmetic from the saved seed."""
    sys.path.insert(0, str(ARCHIVE / "prmers-handoff/vendor"))
    import gmpy2 as g

    position = START + 10
    checkpoint = folder / f"segment-{position}.bin"
    capture, = re.findall(r"^CAPTURE (\d+) ([.0-9]+)$", log, re.M)
    assert int(capture[0]) == position
    modulus = (g.mpz(1) << EXPONENT) - 1
    seed = SOURCE / f"gmp-{START}.bin"
    assert digest(seed) == json.loads((SOURCE / "gmp-control.json").read_bytes())["checks"][str(START)]["hashes"]["x"]
    x = g.mpz.from_bytes(seed.read_bytes(), "big")
    for _ in range(position - START):
        square = x*x
        x = (square & modulus) + (square >> EXPONENT)
        if x >= modulus:
            x -= modulus
    assert x.to_bytes((EXPONENT + 7)//8, "big") == checkpoint.read_bytes()
    print("capture step, read and save ms, GMP match", position, capture[1], digest(checkpoint))


def run_worker(args, folder, limit=48):
    begin = monotonic()
    with subprocess.Popen(args, cwd=folder, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True) as task:
        try:
            while True:
                try:
                    log, _ = task.communicate(timeout=4)
                    break
                except subprocess.TimeoutExpired:
                    if monotonic() - begin > limit:
                        raise TimeoutError(f"Bounded replay ran past {limit} seconds")
                    check_host()
        finally:
            if task.poll() is None:
                task.kill()
                task.wait()
    if task.returncode:
        raise RuntimeError(log[-1200:])
    return log


def measure(size, folder, initial, expected, *, split=False):
    binary, sha = TOOLS[size]
    assert digest(binary) == sha
    if split:
        binary = build_split(folder, size)
    for name, prefix in REGISTER.items():
        source = SOURCE / f"gmp-{prefix}{START}.bin"
        target = folder / f"segment-{prefix}{START}.bin"
        subprocess.run(["/bin/cp", "-c", source, target], check=True)
        assert digest(target) == initial[name]
    check_host()
    begin = monotonic()
    args = [binary, folder, "advance", "portable", str(START), "2"]
    log = run_worker(args, folder)
    active, corrections, recoveries = validate(log, size, split)
    save = monotonic()
    durable_pair(folder, expected)
    finish = monotonic()
    print(size, "M wall, arithmetic, commit, corrections, recoveries",
          finish - begin, active, finish - save, corrections, recoveries, flush=True)
    if split:
        verify_split(folder, log)
    return finish - begin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--split", action="store_true", help="sample inside one M4 product block")
    options = parser.parse_args()
    initial = json.loads((SOURCE / "gmp-control.json").read_bytes())["checks"][str(START)]["hashes"]
    expected = json.loads((REFERENCE / "receipt.json").read_bytes())["hashes"]
    assert expected == json.loads((RACE / "checked-read-15607/check.json").read_bytes())["full_matches"]
    for name in REGISTER:
        assert digest(REFERENCE / f"end-{name}.bin") == expected[name]
    totals = {9: 0, 8: 0}
    with (ARCHIVE / f"prp-{EXPONENT}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if options.split:
            with tempfile.TemporaryDirectory() as tmp:
                measure(8, Path(tmp).resolve(), initial, expected, split=True)
            return
        for size in (9, 8, 8, 9):
            with tempfile.TemporaryDirectory() as tmp:
                totals[size] += measure(size, Path(tmp).resolve(), initial, expected)
    print("paired totals, fraction saved", totals, 1 - totals[8]/totals[9])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    main()
