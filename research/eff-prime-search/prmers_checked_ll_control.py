"""Test the stock block-doubling checker against a known LL fault that passes both Jacobi checks."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile
import zlib

import gmpy2 as g

import ll_jacobi
import prmers_handoff as h


P = 21701
END = P - 2
LIVE = END - 2
BLOCK = 64
GOOD = LIVE // BLOCK * BLOCK


def reference(anchor):
    modulus = (g.mpz(1) << P) - 1
    v, u = g.mpz(4), g.mpz(2)
    saved = {}
    for step in range(1, LIVE + 1):
        v, u = (v * v - 2) % modulus, (u * v) % modulus
        if step in (GOOD, LIVE):
            saved[step] = v, u
    if v.to_bytes((P + 7) // 8, "big") != anchor.read_bytes():
        raise ValueError("from-seed reference disagrees with the known GMP anchor")
    # Bit 4, counting from zero, was the first undetected case in the earlier Jacobi control.
    changed = v ^ 16
    normal, faulty = v, changed
    for step in range(LIVE, END + 1):
        if any(item["status"] != "passed" for item in ll_jacobi.check_symbols(P, step, faulty)):
            raise ValueError("the selected control no longer reproduces the Jacobi blind spot")
        if step < END:
            normal = (normal * normal - 2) % modulus
            faulty = (faulty * faulty - 2) % modulus
    if normal != 0 or int(faulty) % (1 << 64) != 0x2FB1A19BB9F6DEF6:
        raise ValueError("unexpected unmodified or faulty endpoint")
    return [changed, u, *saved[GOOD]]


def write_fixture(path, registers, decoder):
    data = bytearray(struct.pack("<IIIIId", 3, P, 1, LIVE, GOOD, 0.0))
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        scratch = Path(tmp)
        for idx, value in enumerate(registers):
            canonical = scratch / f"input-{idx}.be"
            canonical.write_bytes(value.to_bytes((P + 7) // 8, "big"))
            target = scratch / str(idx)
            subprocess.run([decoder, "create", str(P), str(LIVE), canonical, target],
                           check=True, stdout=subprocess.DEVNULL)
            native = (target / f"llunsafe_m_{P}.ckpt").read_bytes()
            size, rem = divmod(len(native) - 32, 8)
            if rem or size != 1024 * 8:
                raise ValueError("unexpected control transform size")
            data.extend(native[28:28 + size])
    data.extend(bytes(4 * size))
    data.extend(struct.pack("<I", (~zlib.crc32(data) & 0xffffffff) ^ 0xa23777ac))
    with path.open("xb") as out:
        out.write(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path, help="new evidence directory")
    parser.add_argument("decoder", type=Path, help="mlucas_export_marin with extract-llsafe2")
    parser.add_argument("anchor", type=Path, help="known prime's big-endian step-21697 GMP residue")
    parser.add_argument("stock", type=Path, help="installed PrMers executable")
    args = parser.parse_args()
    stage, decoder, stock = args.parent.resolve(), args.decoder.resolve(), args.stock.resolve()
    if h.digest(stock) != h.RUNTIME["prmers"]:
        raise ValueError("unexpected PrMers executable")
    registers = reference(args.anchor)
    stage.mkdir(mode=0o700)
    run = stage / "native"
    run.mkdir()
    checkpoint = run / f"llsafe2_m_{P}.ckpt"
    write_fixture(checkpoint, registers, decoder)
    initial_sha = h.digest(checkpoint)
    commands = [str(stock), str(P), "-llsafe2", "-llsafeb", str(BLOCK), "-engine-marin", "-d", "0",
                "-t", "14400", "-f", str(run)]
    # Retain the completed native file so every byte of the corrected result can be checked.
    sandbox = ('(version 1)(allow default)(deny network*)(deny file-write*)'
               '(allow file-write* (subpath ' + json.dumps(str(run)) + ')(literal "/dev/null")(literal "/dev/tty"))'
               '(deny file-write* (literal ' + json.dumps(str(run / "results.txt")) + '))')
    with (run / "native.log").open("xb") as out:
        process = subprocess.run(["/usr/bin/sandbox-exec", "-p", sandbox, *commands], cwd=run, stdout=out,
                                 stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, timeout=180)
    trace = (run / "native.log").read_text()
    required = ["Resuming from a checkpoint.", f"Check FAILED! iter={END-1}", f"Restore iter={GOOD}",
                f"Check passed! iter={END-1}", f"2^{P} - 1 is prime"]
    positions = [trace.find(marker) for marker in required]
    if min(positions) < 0 or positions != sorted(positions):
        raise ValueError("missing the ordered resume, failure, rollback, corrected check or prime result")
    subprocess.run([decoder, "extract-llsafe2", str(P), checkpoint, stage], check=True)
    raw = (stage / f"llsafe2-{END}.bin").read_bytes()
    report = h.read_json(run / f"{P}_llsafe2_result.json")
    if raw != bytes((P + 7) // 8) or not isinstance(report, dict) or (
            report.get("status"), report.get("exponent"), report.get("errors", {}).get("gerbicz")
            ) != ("P", P, 1):
        raise ValueError("stock report or complete corrected residue disagrees with the known prime")
    receipt = {"exponent": P, "checked_mode": "LL-SAFE2", "fault_step": LIVE, "xor_mask": 16,
               "last_trusted_step": GOOD, "faulty_unchecked_endpoint_low64": "2FB1A19BB9F6DEF6",
               "both_jacobi_symbols_passed_all_three_states": True, "native_detected_fault": True,
               "recovered_from_step": GOOD, "corrected_step": END, "corrected_full_zero_bytes": len(raw),
               "corrected_sha256": hashlib.sha256(raw).hexdigest(), "fixture_sha256": initial_sha,
               "native_log_sha256": h.digest(run / "native.log"), "stock_binary_sha256": h.digest(stock),
               "exit_with_aggregate_write_deferred": process.returncode}
    h.write_json(stage / "receipt.json", receipt)
    print(json.dumps(receipt))


if __name__ == "__main__":
    main()
