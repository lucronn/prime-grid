"""Reproduce the shortened LL and Pépin certificate controls, including the CLI."""

import json
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile

from flint import fmpz

PROJECT = Path.home() / "Projects/eff-prime-search"
sys.path.insert(0, str(PROJECT))
from ll_prefix import publish_checkpoint
from verify_prime_suffix import ll_boundary, verify_ll, verify_pepin


def cli(code, message, *args):
    run = subprocess.run([sys.executable, "-B", PROJECT / "verify_prime_suffix.py", *args],
                         capture_output=True, text=True, check=False)
    assert run.returncode == code and message in run.stdout + run.stderr, run


def trace(x, steps, modulus):
    # CPython integers with ordinary division, independent of the two GMP paths.
    for _ in range(steps):
        x = (x*x - 2) % modulus
    return x


def standard(folder):
    small = [p for p in range(13, 128) if gcd(p, 6) == 1]
    known = [521, 607, 1279, 2203, 2281, 3217, 4253]
    passed = []
    rejected = []
    for p in small + known:
        n = (1 << p) - 1
        steps = (p - 1) // 4 - 1
        start = p - 2 - steps
        assert start == ll_boundary(p)
        seed = trace(4, start, n)
        prime = p in known or bool(fmpz(n).is_prime())
        assert (trace(seed, steps, n) == 0) == prime
        for label, x in (("standard", seed), ("negative", (-seed) % n)):
            path, _ = publish_checkpoint(folder / label, p, start, x)
            assert verify_ll(p, path) == prime
        (passed if prime else rejected).append(p)
    return {"prime": passed, "composite": rejected}


def ll_controls(folder):
    p = 13
    n = (1 << p) - 1
    x = trace(4, 9, n)
    assert trace(x, 2, n) == 0
    valid, _ = publish_checkpoint(folder, p, 9, x)
    cli(0, "Proved prime", "13", valid)
    early, _ = publish_checkpoint(folder, p, 7, trace(4, 7, n))
    cli(0, "Proved prime", "13", early)
    cli(2, "header", "17", valid)
    changed, _ = publish_checkpoint(folder / "bad", p, 9, x ^ 1)
    cli(1, "undetermined", "13", changed)
    bad, _ = publish_checkpoint(folder / "noncanonical", p, 9, n)
    cli(2, "Noncanonical", "13", bad)
    raw = valid.read_bytes()
    malformed = folder / "malformed"
    for data in (raw[:5], raw[:-1], raw + b"\x00", raw[:-1] + bytes([raw[-1] ^ 1])):
        malformed.write_bytes(data)
        cli(2, "error", "13", malformed)

    # Genuine false positives if one accepts the excluded exponent or a short tail.
    for p, steps, seed, divisor in ((11, 1, 64, 23), (23, 2, 2339992, 47), (23, 0, 0, 47)):
        n = (1 << p) - 1
        assert n % divisor == 0 and trace(seed, steps, n) == 0
        path, _ = publish_checkpoint(folder, p, p - 2 - steps, seed)
        cli(2, "error", str(p), path)

    witnesses = [a for a in range(8191) if trace(a, 2, 8191) == 0]
    assert len(witnesses) == 4
    # Every seed for M23 reduces to a seed modulo 47.
    assert not any(trace(a, 4, 47) == 0 for a in range(47))
    return {"M13_all_valid_seeds": witnesses, "M11_exception": 64,
            "M23_late_false_positive": 2339992}


def pepin_controls(folder):
    witness = folder / "pepin.be"
    for p in (16, 32, 64, 128):
        n = (1 << p) + 1
        start = 3*p // 4
        seed = pow(3, 1 << start, n)
        witness.write_bytes(seed.to_bytes(p//8 + 1, "big"))
        prime = bool(fmpz(n).is_prime())
        assert (pow(seed, 1 << (p - 1 - start), n) == n-1) == prime
        assert verify_pepin(p, witness) == prime
        cli(0 if prime else 1, "prime" if prime else "undetermined",
            "--fermat", str(p), witness)
    n = (1 << 32) + 1
    seed = 4227438831
    assert n == 641*6700417 and pow(seed, 64, n) == n - 1
    witness.write_bytes(seed.to_bytes(5, "big"))
    cli(1, "undetermined", "--fermat", "32", witness)
    witness.write_bytes(n.to_bytes(5, "big"))
    cli(2, "noncanonical", "--fermat", "32", witness)
    witness.write_bytes(b"\x01")
    cli(2, "expected", "--fermat", "16", witness)
    cli(2, "power of two", "--fermat", "24", witness)
    return {"prime": [16], "composite": [32, 64, 128], "F5_late_false_positive": seed}


def main():
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        record = {"LL": standard(folder), "controls": ll_controls(folder),
                  "pepin": pepin_controls(folder)}
    record["projected_steps"] = [
        {"p": p, "checkpoint": ll_boundary(p), "suffix": p-2-ll_boundary(p), "full": p-2}
        for p in (332268407, 337223773)]
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(record, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == record
    print(len(record["LL"]["prime"]), len(record["LL"]["composite"]), record["projected_steps"])


if __name__ == "__main__":
    main()
