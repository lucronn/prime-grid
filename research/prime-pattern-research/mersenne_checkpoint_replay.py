"""Scratch-only restart and stock proof assembly controls for Mersenne PRP captures."""

import argparse
import fcntl
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from time import perf_counter
import zlib

from mersenne_guarded_replay import END, REFERENCE, SOURCE, START, digest, measure
from mersenne_proof_power import ARCHIVE, EXPONENT, NATIVE_PROOFS, SHORT, proof_from_points, proof_points

sys.path[:0] = [str(ARCHIVE / f"prp-{EXPONENT}"), str(ARCHIVE / "prmers-handoff/vendor")]
import gmpy2 as g
from verify_prp_proof import verify

BLOCK = 64
INTERVAL = 2048
SAMPLE = START + 10
CAPTURE_HASH = "ba5e1d11a027265dd3335ca1316e9b5898dec324d85a127db33ac6494cc5c563"
SOURCES = {
    "ProofSetMarin.cpp": "15d84d9d7a3c56cb4b9c01c3f3152c11526f341af6c63f18ba3bed40ccd35bcf",
    "ProofMarin.cpp": "f49639e0536143927a48b5de21b4769f2a6b18b801e4404b6c3e87cde79f2b83",
    "GmpUtils.cpp": "726fa6ad646e548fcdf26e6c75e10149f63fd5903a0776ad1d835f2293eb83b6",
    "Crc32.cpp": "2da7da0f929b4244e3dd3a8c1683d01066aba1c1b9e5023d15cef424d70a86f7",
    "Timer.cpp": "655e77a627a8e84c875e91489dc59bc77944c44a3aec9ca48c6bc08047eb0f7c",
    "sha3.cpp": "0a977088dc249969d663bd86a3913a8b3576d69d2c387b412efc4e7c784933b8",
}


def build_stock(directory, sources):
    """Build the unmodified PrMers CPU proof reader and assembler with a tiny driver."""
    for name, expected in SOURCES.items():
        assert digest(sources / name) == expected
    source = directory / "driver.cpp"
    source.write_text(r"""
#include "core/ProofSetMarin.hpp"
#include <fstream>
#include <iostream>
int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const unsigned p = std::stoul(argv[1]), k = std::stoul(argv[2]);
    core::ProofSetMarin points(p, k);
    if (p == 332268407) {
        // Codec test only. The supplied sample is a surrogate for the first point.
        const auto words = points.load(points.proofPoints(p, k).front());
        std::ofstream out(argv[3], std::ios::binary);
        out.write(reinterpret_cast<const char*>(words.data()), words.size()*4);
        out.close();
        return out.fail() ? 2 : 0;
    }
    if (!points.canDo(points.location(), p, k, p)) return 3;
    const auto proof = points.computeProof();
    proof.save(argv[3]);
    const auto read = core::ProofMarin::load(argv[3]);
    if (read.E != p || read.B != proof.B || read.middles != proof.middles) return 4;
}
""")
    binary = directory / "assemble"
    subprocess.run(["clang++", "-std=c++20", "-O2", "-I", SHORT / "upstream/include",
                    "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib", source,
                    *(sources / name for name in SOURCES), "-lgmpxx", "-lgmp", "-o", binary],
                   cwd=directory, check=True, timeout=45)
    return binary


def require(condition, message):
    if not condition:
        raise ValueError(message)


def synced(path, data):
    with path.open("xb") as out:
        out.write(data)
        out.flush()
        os.fsync(out.fileno())


def sync_dir(folder):
    fd = os.open(folder, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def canonical(raw, p):
    """All working registers have the minimal fixed byte width, most significant byte first."""
    require(len(raw) == (p + 7)//8, "width")
    top = (1 << ((p - 1) % 8 + 1)) - 1
    require(raw[0] <= top, "padding")
    require(raw[0] or raw.count(0) != len(raw), "zero")
    require(raw[0] != top or raw.count(255, 1) != len(raw) - 1, "modulus")
    return raw


def encode(raw, p):
    payload = canonical(raw, p)[::-1].ljust(4*((p + 31)//32), b"\0")
    return zlib.crc32(payload).to_bytes(4, "little") + payload


def decode(data, p):
    require(len(data) == 4 + 4*((p + 31)//32), "point size")
    width = (p + 7)//8
    require(zlib.crc32(memoryview(data)[4:]) == int.from_bytes(data[:4], "little"), "CRC")
    require(not any(data[4+width:]), "word padding")
    return canonical(data[3+width:3:-1], p)


def fixtures():
    base = ARCHIVE / "prp-proof-controls"
    for p, steps in [(1279, (640, 1279)), (1283, (642, 1283)), (2203, (18, 35, 53))]:
        stage = base / "proof-loss/interrupted" if p == 2203 else base / str(p)
        for t in steps:
            data = (stage / str(p) / "proof" / str(t)).read_bytes()
            raw = pow(3, 1 << t, (1 << p)-1).to_bytes((p + 7)//8, "big")
            assert encode(raw, p) == data and decode(data, p) == raw
    print("seven native fixtures matched", flush=True)


def save_point(stage, p, step, raw):
    point = stage / str(step)
    synced(point, encode(raw, p))
    require(decode(point.read_bytes(), p) == raw, "point readback")
    return sha256(raw).hexdigest()


def endpoints(folder, end):
    return [folder / f"segment-{prefix}{end}.bin" for prefix in ("", "product-")]


def publish(stage, p, power, start, end, parent, registers, captures):
    """One writer. Only a successful checked interval is renamed into the restart history."""
    receipt = dict(p=p, power=power, start=start, end=end, parent=parent,
                   registers=registers, captures=captures)
    data = json.dumps(receipt, sort_keys=True).encode()
    synced(stage / "receipt", data)
    sync_dir(stage)
    stage.rename(stage.parent / f"checked-{end:09}")
    sync_dir(stage.parent)
    return sha256(data).hexdigest()


def restore(root, p, power, start, ends, points, anchor):
    """Ignore incomplete stages. Require a contiguous committed history with intact proof data."""
    accepted = sorted(root.glob("checked-*"))
    require(0 < len(accepted) <= len(ends), "history length")
    parent = anchor
    paths = {}
    for folder, end in zip(accepted, ends):
        require(folder.name == f"checked-{end:09}", "history gap")
        data = (folder / "receipt").read_bytes()
        row = json.loads(data)
        require((row["p"], row["power"], row["start"], row["end"], row["parent"])
                == (p, power, start, end, parent), "history link")
        needed = [t for t in points if start < t <= end]
        require(set(row["captures"]) == {str(t) for t in needed}, "schedule")
        for t in needed:
            path = folder / str(t)
            raw = decode(path.read_bytes(), p)
            require(sha256(raw).hexdigest() == row["captures"][str(t)], "point identity")
            paths[t] = path
        start = end
        parent = sha256(data).hexdigest()
    registers = [canonical(path.read_bytes(), p) for path in endpoints(accepted[-1], start)]
    require([sha256(raw).hexdigest() for raw in registers] == row["registers"], "register identity")
    return start, parent, registers, paths


def intervals(p):
    phase = p % BLOCK
    return [*range(phase + INTERVAL, p, INTERVAL), p]


def advance(root, p, k, stop=None):
    """CPU analogue of the guarded worker. Stage captures first and publish after the check."""
    modulus = (g.mpz(1) << p) - 1
    phase = p % BLOCK
    seed = g.powmod(3, 1 << phase, modulus)
    requested = set(proof_points(p, k))
    ends = intervals(p)
    if any(root.glob("checked-*")):
        start, parent, registers, _ = restore(root, p, k, 0, ends, requested, "base-3")
        x, product = (g.mpz.from_bytes(b, "big") for b in registers)
    else:
        start, parent, x, product = 0, "base-3", g.mpz(3), g.mpz(1)
    width = (p + 7)//8
    for end in ends:
        if end <= start:
            continue
        stage = Path(tempfile.mkdtemp(prefix="pending-", dir=root))
        captures = {}
        for t in range(start + 1, end + 1):
            x = x*x % modulus
            if t in requested:
                captures[t] = save_point(stage, p, t, x.to_bytes(width, "big"))
                if stop == "interrupt" and start and len(captures) == 2:
                    os._exit(73)
            if t % BLOCK == phase:
                previous = product
                product = previous*x % modulus
        if stop == "bad product":
            product = (product + 1) % modulus
        require(product == g.powmod(previous, 1 << BLOCK, modulus)*seed % modulus, "Gerbicz")
        require(set(captures) == {t for t in requested if start < t <= end}, "schedule")
        registers = []
        for path, value in zip(endpoints(stage, end), (x, product), strict=True):
            raw = value.to_bytes(width, "big")
            synced(path, raw)
            registers.append(sha256(raw).hexdigest())
        parent = publish(stage, p, k, start, end, parent, registers, captures)
        start = end


def expect_failure(operation, reason):
    try:
        operation()
    except ValueError as error:
        assert str(error) == reason, str(error)
        return
    raise AssertionError(f"accepted {reason}")


def controls(root, p, k, binary):
    points = proof_points(p, k)
    ends = intervals(p)

    def resume():
        return restore(root, p, k, 0, ends, points, "base-3")

    task = multiprocessing.get_context("spawn").Process(target=advance, args=(root, p, k, "interrupt"))
    task.start()
    task.join(20)
    if task.is_alive():
        task.kill()
        task.join()
    assert task.exitcode == 73
    first = resume()
    assert first[0] == ends[0]
    assert len(list(root.glob("pending-*/[0-9]*"))) == 2
    expect_failure(lambda: advance(root, p, k, "bad product"), "Gerbicz")
    assert resume() == first
    advance(root, p, k)
    last, _, registers, saved = resume()
    assert last == p and sorted(saved) == points
    assert registers[0] == decode(saved[p].read_bytes(), p)

    # Tamper only with disposable copies before creating native reader links.
    original = saved[p].read_bytes()
    bad = bytearray(original)
    bad[4] ^= 1
    for altered, reason in [(bad, "CRC"), (original + b"\0", "point size"),
                            (saved[points[0]].read_bytes(), "point identity")]:
        saved[p].write_bytes(altered)
        expect_failure(resume, reason)
        saved[p].write_bytes(original)
    x_path, d_path = endpoints(saved[p].parent, p)
    d_path.write_bytes(x_path.read_bytes())
    expect_failure(resume, "register identity")
    d_path.write_bytes(registers[1])
    assert resume()[2] == registers

    folder = root / str(p) / "proof"
    folder.mkdir(parents=True)
    values = {}
    for step, source in saved.items():
        (folder / str(step)).hardlink_to(source)
        values[step] = g.mpz.from_bytes(decode(source.read_bytes(), p), "big")
    proof = root / f"{p}-{k}.proof"
    expected = proof_from_points(p, k, values)
    if binary:
        subprocess.run([binary, str(p), str(k), proof], cwd=root, check=True,
                       stdout=subprocess.PIPE, timeout=25)
        assert proof.read_bytes() == expected
    else:
        proof.write_bytes(expected)
    result = verify(proof, p)
    assert result["proof_verified"] and result["sha256"] == NATIVE_PROOFS[p][k]
    assert result["base3_fermat_test_passed"] == (p == 9689)
    print("restart match", p, k, "intervals", len(ends), "resumed from", first[0],
          "points", len(saved), "proof", result["sha256"], flush=True)


def full_sample(root, binary):
    """Replay a real split and test the format at physical width in a private directory."""
    p = EXPONENT
    stage = root / "pending-sample"
    stage.mkdir()
    initial = json.loads((SOURCE / "gmp-control.json").read_bytes())["checks"][str(START)]["hashes"]
    expected = json.loads((REFERENCE / "receipt.json").read_bytes())["hashes"]
    anchor = sha256(json.dumps(initial, sort_keys=True).encode()).hexdigest()
    with (ARCHIVE / f"prp-{p}/worker.lock").open("rb") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        measure(8, stage, initial, expected, split=True)
    begin = perf_counter()
    raw = (stage / f"segment-{SAMPLE}.bin").read_bytes()
    fingerprint = save_point(stage, p, SAMPLE, raw)
    assert fingerprint == CAPTURE_HASH
    hashes = [expected["x"], expected["d"]]
    receipt = publish(stage, p, 10, START, END, anchor, hashes, {SAMPLE: fingerprint})
    written = perf_counter()
    end, parent, registers, paths = restore(root, p, 10, START, [END], [SAMPLE], anchor)
    restored = perf_counter()
    assert end == END and parent == receipt
    assert [sha256(b).hexdigest() for b in registers] == hashes
    print("native record bytes", paths[SAMPLE].stat().st_size,
          "conversion, sync, readback and publish s", written - begin,
          "scratch restore incl two registers s", restored - written, flush=True)
    if binary:
        folder = root / str(p) / "proof"
        folder.mkdir(parents=True)
        first = proof_points(p, 10)[0]
        assert (first - START) % BLOCK == SAMPLE - START
        (folder / str(first)).hardlink_to(paths[SAMPLE])
        out = root / "readback"
        begin = perf_counter()
        subprocess.run([binary, str(p), "10", out], cwd=root, check=True, timeout=10)
        finish = perf_counter()
        assert out.read_bytes() == raw[::-1].ljust(4*((p + 31)//32), b"\0")
        print("stock surrogate load and output s", finish - begin)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, help="directory of six pinned PrMers .cpp files")
    parser.add_argument("--full-sample", action="store_true", help="run one paced M4 replay instead of miniatures")
    args = parser.parse_args()
    fixtures()
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp).resolve()
        binary = build_stock(base, args.stock.resolve()) if args.stock else None
        if args.full_sample:
            full_sample(base, binary)
        else:
            for p, powers in NATIVE_PROOFS.items():
                for k in powers:
                    folder = base / f"{p}-{k}"
                    folder.mkdir()
                    controls(folder, p, k, binary)
        print("stock reader", bool(binary))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    main()
