"""Compare proof powers on isolated PrMers controls and price the CPU replay."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from time import perf_counter, process_time

EXPONENT = 332_268_407
DAY = 86_400
ARCHIVE = Path.home() / "Library/Application Support/eff-prime-search"
SHORT = ARCHIVE / f"short-transform-{EXPONENT}"
STOCK = ARCHIVE / "prmers-ll"


def proof_points(p, power):
    """The stock proof includes the terminal residue and successive midpoint sums."""
    last = (p + (1 << power) - 1) >> power
    odd = power - ((p - 1) % (1 << power)).bit_count()
    if last <= odd:
        raise ValueError("Midpoint sums would reach or pass the terminal residue")
    points = [0]
    span = p
    for _ in range(power):
        span = (span + 1) // 2
        points += [x + span for x in points]
    points[0] = p
    assert len(set(points)) == 2**power and max(points) == p
    assert min(points) == last
    return sorted(points)


def lucas_lehmer(p):
    modulus = (1 << p) - 1
    value = 4
    for _ in range(p - 2):
        value = (value*value - 2) % modulus
    return value


def check_stock(stage, p, power, worker, verify):
    """Use the production executable, settings and proof reader in a scratch directory."""
    span = proof_points(p, power)[0]
    policy = ('(version 1)(allow default)(deny network*)(deny file-write*)'
              '(allow file-write* (subpath ' + json.dumps(str(stage)) +
              ')(literal "/dev/null")(literal "/dev/tty"))')
    args = ["/usr/bin/sandbox-exec", "-p", policy, STOCK / "prmers", str(p),
            "-prp", "-engine-marin", "-glblock", "64", "-checklevel", "32",
            "-proof", str(power), "-d", "0", "-t", "14400", "-f", stage]
    begin = perf_counter()
    result = subprocess.run(args, cwd=stage, stdin=subprocess.DEVNULL,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            timeout=55, text=True)
    native = perf_counter() - begin
    if result.returncode not in (0, 1) or "Verification result: SUCCESS" not in result.stdout:
        raise RuntimeError(result.stdout[-1800:])
    row = json.loads((stage / f"{p}_prp_result.json").read_bytes())
    assert worker.stock_result(row, p) and row["proof"]["power"] == power
    assert row in [json.loads(line) for line in (stage / "results.txt").read_text().splitlines()]
    assert row["errors"]["gerbicz"] == 0
    begin = perf_counter()
    receipt = worker.checked_proof(stage, p, row, verify)
    independent = perf_counter() - begin
    assert receipt["proof_verified"] and receipt["final_verifier_squarings"] == span
    proof = (stage / "proof" / f"{p}-{power}.proof").read_bytes()
    records = proof.split(b"\n", 5)[-1]
    width = (p + 7) // 8
    assert len(records) == width * (power + 1)
    final = int.from_bytes(records[:width], "little")
    assert final == pow(3, 1 << p, (1 << p) - 1)
    assert (row["status"] == "P") == (final == 9)
    times = re.findall(r"Proof (?:generated|verified) in ([0-9.]+) seconds", result.stdout)
    assert len(times) == 2
    print("stock", p, row["status"], "power", power, "span", span, "s", round(native, 4),
          "generation/verify", *times, "independent ms", round(1e3*independent, 3),
          "proof", receipt["sha256"], flush=True)
    return records


def native_controls(exponents):
    import screened_prp_worker as worker
    from verify_prp_proof import verify

    for name, digest in worker.h.RUNTIME.items():
        assert worker.h.digest(STOCK / name) == digest
    for p in exponents:
        residue = lucas_lehmer(p)
        assert (residue == 0) == (p == 9689)
        powers = (7, 10) if p == 8179 else (10, 7)
        traces = {}
        for power in powers:
            with tempfile.TemporaryDirectory() as tmp:
                traces[power] = check_stock(Path(tmp).resolve(), p, power, worker, verify)
        assert traces[10].startswith(traces[7])
        assert (residue == 0) == (int.from_bytes(traces[7][:(p + 7)//8], "little") == 9)
        print("common prefix bytes, independent LL low word", len(traces[7]),
              f"{residue % 2**64:016X}", flush=True)


# SHA-256 of the complete native proof files from the paired control runs.
NATIVE_PROOFS = {
    8179: {7: "af74fd714cdfd4340acc9f80bba39c6705b1905a2d6691a0e0fa20e41c084dde",
           10: "6671d2e824f630186f3dd331e491fab3bfbe878f5fcac040c089cc54411bc42a"},
    8191: {7: "858b0aab345dc1afb1311ebf2a573c55f2d256c8932fe18690ddaece3711032b",
           10: "5852c622dc1afe5d8fd3340f6e5795fc122c31015a54f27cc353cf0117d7a78e"},
    9689: {7: "dc6269b3cc80680347dbb6a22bf8dfbe7a3de8118423c86edcb3889b9091c6fb",
           10: "f6418b253244aaf83ba00c77c2cad2728402c09e0aa65763748632145187881f"},
}


def captured_points(p, k):
    """Read proof points inside a product block, keeping the original product cadence."""
    import gmpy2 as g

    modulus = (g.mpz(1) << p) - 1
    phase = p % 64
    requested = set(proof_points(p, k))
    saved = {}
    x = g.mpz(3)
    checks = 0
    for step in range(1, p + 1):
        x = x*x % modulus
        if step in requested:
            saved[step] = x
        if step == phase:
            initial = product = x
        elif step % 64 == phase:
            previous = product
            product = previous*x % modulus
            if step == p or (step - phase) % 2048 == 0:
                assert product == g.powmod(previous, 1 << 64, modulus)*initial % modulus
                checks += 1
    assert saved.keys() == requested
    print("capture", p, "mid-block", sum(t % 64 != phase for t in saved),
          "full or partial checks", checks)
    return saved


def proof_from_points(p, k, saved):
    """Reconstruct the standard v2 file with the native tree evaluated level by level."""
    import gmpy2 as g

    width = (p + 7) // 8
    modulus = (g.mpz(1) << p) - 1
    points = proof_points(p, k)
    body = saved[p].to_bytes(width, "little")
    digest = hashlib.sha3_256(body).digest()
    challenges = []
    for level in range(k):
        stride = 1 << (k - level - 1)
        terms = [saved[t] for t in points[stride-1::2*stride]]
        for challenge in reversed(challenges):
            terms = [g.powmod(a, challenge, modulus)*b % modulus
                     for a, b in zip(terms[::2], terms[1::2], strict=True)]
        assert len(terms) == 1
        raw = terms[0].to_bytes(width, "little")
        digest = hashlib.sha3_256(digest + raw).digest()
        challenges.append(int.from_bytes(digest[:8], "little"))
        body += raw
    header = f"PRP PROOF\nVERSION=2\nHASHSIZE=64\nPOWER={k}\nNUMBER=M{p}\n"
    return header.encode("ascii") + body


def capture_controls():
    from verify_prp_proof import verify

    with tempfile.TemporaryDirectory() as tmp:
        for p, references in NATIVE_PROOFS.items():
            saved = captured_points(p, 10)
            for k, expected in references.items():
                proof = Path(tmp) / f"{p}-{k}.proof"
                proof.write_bytes(proof_from_points(p, k, saved))
                result = verify(proof, p)
                assert result["sha256"] == expected and result["proof_verified"]
                assert result["base3_fermat_test_passed"] == (p == 9689)
                print("native proof match", p, k, proof.stat().st_size)


def calibrate():
    """Run the independent verifier's square-and-fold loop on a known test vector."""
    import gmpy2 as g

    p = EXPONENT
    modulus = (g.mpz(1) << p) - 1
    width = (p + 7) // 8
    record = json.loads((SHORT / "scaled/cpu-result.json").read_bytes())
    raw = (SHORT / "prp-verified-4151.bin").read_bytes()
    assert len(raw) == width and hashlib.sha256(raw).hexdigest() == record["reference_input_sha256"]
    left = g.mpz.from_bytes(raw, "big")
    del raw
    elapsed = []
    print("GMP", g.mp_version(), "gmpy2", g.version(), flush=True)
    for step in range(1, 5):
        cpu = process_time()
        start = perf_counter()
        square = left * left
        left = (square & modulus) + (square >> p)
        if left >= modulus:
            left -= modulus
        elapsed.append(perf_counter() - start)
        print("step", 4151 + step, "wall", elapsed[-1], "cpu", process_time() - cpu, flush=True)
        if step in (1, 4):
            expected = (SHORT / f"gmp-after-{step}.bin").read_bytes()
            if step == 1:
                assert hashlib.sha256(expected).hexdigest() == record["gmp_reference_sha256"]
            assert left.to_bytes(width, "big") == expected
            del expected
    print("mean seconds per square", sum(elapsed)/len(elapsed))


def counts(power):
    points = proof_points(EXPONENT, power)
    # The merge tree at level i has 2**i leaves and 2**i - 1 internal nodes.
    merges = sum(2**i - 1 for i in range(power))
    assert merges == len(points) - 1 - power
    odd_steps = 0
    span = EXPONENT
    for _ in range(power):
        odd_steps += span % 2
        span = (span + 1) // 2
    assert span == points[0]
    assert set(proof_points(EXPONENT, 7)).issubset(points)
    assert points[0] > 19_575
    if power in (7, 10):
        off_product = sum((t - 19_575) % 64 != 0 for t in points)
        off_check = sum((t - 19_575) % 2048 != 0 for t in points)
        print("points outside product and check boundaries", off_product, off_check)
    raw = len(points) * (4 + 4*((EXPONENT + 31)//32))
    proof = (power + 1)*((EXPONENT + 7)//8)
    print("power, span, merges, odds, raw bytes, proof payload", power, span, merges,
          odd_steps, raw, proof)
    return span, merges, odd_steps


def geometry_checks():
    """Compare the closed feasibility condition to enumerated checkpoint schedules."""
    checked = 0
    for p in [*range(3, 512, 2), 4421, 4423, 8179, 8191, 9689, EXPONENT]:
        offsets = [0]
        for k in range(1, 13):
            span = (p + (1 << k) - 1) >> k
            offsets += [x + span for x in offsets]
            expected = sorted([p] + offsets[1:])
            valid = expected[-1] == p and len(set(expected)) == len(expected)
            try:
                result = proof_points(p, k)
            except ValueError:
                assert not valid
            else:
                assert valid and result == expected
            checked += 1
    print("point-set checks", checked)


def service(k, count, main, gpu, cpu):
    """Explicit illustrative prices. All inputs and returned service times are seconds."""
    span, merges, odd = count
    proof_gpu = 2**k + (span + odd + 96*(merges + 2*k))*gpu
    independent = (span + 4*odd + 384*2*k)*cpu + 180*(k + 1)
    return EXPONENT*main + proof_gpu, independent


def comparison():
    geometry_checks()
    cases = {k: counts(k) for k in range(7, 13)}
    saved = cases[7][0] - cases[10][0]
    assert saved == 2_271_366 and cases[10][1] - cases[7][1] == 893
    print("7 to 10 final squares saved", saved)
    main = 185.85 / 2048
    for cpu in (0.7898870832577813, 156.62/48):
        times = {k: service(k, case, main, main, cpu) for k, case in cases.items()}
        print("fold seconds, saved tail days", cpu, saved * cpu / DAY)
        print("power, native days, independent days, serial days, parallel period days")
        for k, pair in times.items():
            print(k, *(round(x/DAY, 6) for x in (*pair, sum(pair), max(pair))))
        for mode, statistic in (("serial", sum), ("pipelined", max)):
            base, new = (statistic(times[k]) for k in (7, 10))
            print(mode, "7 to 10 saved days, percent, speedup",
                  (base - new) / DAY, 100*(1 - new/base), base/new)
        delta_gpu = times[7][0] - times[10][0]
        delta_cpu = times[7][1] - times[10][1]
        assert abs(delta_gpu - (2_185_061*main - 896)) < 1e-6
        assert abs(delta_cpu - (2_269_058*cpu - 540)) < 1e-6
        print("additional ms/main step to lose the native gain", 1e3*delta_gpu/EXPONENT)
        for k in (7, 10):
            gpu, independent = times[k]
            print("power, main ms where CPU becomes bottleneck", k,
                  1e3*(independent - (gpu - EXPONENT*main))/EXPONENT)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", nargs="+", type=int, choices=(8179, 8191, 9689),
                        help="two stock PrMers runs per control exponent on M4")
    parser.add_argument("--calibrate", action="store_true", help="four full-width CPU squares")
    parser.add_argument("--capture", action="store_true", help="CPU replay of six stock proofs")
    args = parser.parse_args()
    comparison()
    if args.native or args.calibrate or args.capture:
        sys.path[:0] = [str(ARCHIVE / folder) for folder in (
            f"prp-{EXPONENT}", "mfakto-78", "prmers-handoff/vendor")]
    if args.native:
        native_controls(args.native)
    if args.calibrate:
        calibrate()
    if args.capture:
        capture_controls()
