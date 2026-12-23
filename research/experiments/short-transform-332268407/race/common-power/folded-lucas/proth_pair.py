"""Replay the Proth mask and time short pair or chain samples under a CPU cap."""

import json
from pathlib import Path
import resource
from secrets import randbelow, randbits
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

from flint import fmpz

from paired_band import COUNT, DATA, REPORT, TAG
from transfer import PARENT, RECORD, digest, source
from twist_all import twist_weight


def select():
    pool = json.loads((PARENT / "pool.json").read_bytes())
    report = json.loads(REPORT.read_bytes())["result"]
    proth = report["families"]["proth"]
    with (PARENT / "candidates.bits").open("rb") as stream:
        stream.seek(COUNT // 8)
        mask = bytearray(stream.read())
    assert digest(mask) == pool["native"]["kept_sha256"]
    for j, _ in RECORD.iter_unpack(source()):
        mask[j // 8] &= ~(1 << (j % 8))
    assert digest(mask) == proth["before_sha256"]
    certificate = DATA.read_bytes()
    assert digest(certificate) == report["certificate_sha256"]
    for index, _ in RECORD.iter_unpack(certificate):
        if index & TAG:
            j = index ^ TAG
            mask[j // 8] &= ~(1 << (j % 8))
    assert digest(mask) == proth["after_sha256"]
    j = next(i for i in range(7 * COUNT // 8, COUNT) if mask[i // 8] & (1 << (i % 8)))
    k = 5**24 * (1 + 6 * j)
    assert k.bit_length() == 86 and pool["design"]["m"] == 332192752
    return j, k, pool["design"]["m"]


def twist(k, m, weighted):
    """Use integer weights on the chain and uniform 128-bit primes on single pairs."""
    while True:
        s = randbits(128) if weighted else 2**127 + 2 * randbits(126) + 1
        if s < 3 or s % 2 == 0 or not fmpz(s).is_prime():
            continue
        if weighted and randbelow(32 << 128) >= twist_weight(s, 128):
            continue
        residue = (k * pow(2, m, s) + 1) % s
        if residue:
            return s, int(fmpz(residue).jacobi(s))


def cpu_seconds():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time() + children.ru_utime + children.ru_stime


def run(full, chain):
    if full:
        j, k, m = select()
    else:
        j, m = 7 * COUNT // 8, 32768
        k = 5**24 * (1 + 6 * j)
    print("position, k, m", j, k, m, flush=True)
    draws = []
    for count in ((12, 4, 2) if chain else (4,)):
        start = process_time()
        wall = perf_counter()
        group = [twist(k, m, chain) for _ in range(count)]
        elapsed = perf_counter() - wall
        used = process_time() - start
        print("twists, CPU, wall", count, used, elapsed, flush=True)
        print("bits and tags", [(s.bit_length(), tag) for s, tag in group])
        draws.extend(group)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "pair"
        prefix = Path("/opt/homebrew/opt/gmp")
        command = ["c++", "-std=c++17", "-O2", "-Wall", "-Wextra"]
        if prefix.is_dir():
            command.extend(["-isystem", prefix / "include", "-L" + str(prefix / "lib")])
        cpp = Path(__file__).with_suffix(".cpp")
        subprocess.run([*command, cpp, "-lgmp", "-o", exe], check=True)
        budget = min(3, int(4.5 - cpu_seconds()))
        if budget < 1:
            raise RuntimeError("insufficient CPU budget for the bounded pair sample")
        print("h count last_power_bits draw_cpu draw_wall mean_step_cpu mean_step_wall peak_rss", flush=True)
        args = [exe, str(m), str(k)]
        if chain:
            args.append("--chain")
        subprocess.run([*args, *(str(s) for s, _ in draws)], check=True,
                       preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_CPU, (budget, budget)))
    print("total driver and children CPU seconds", cpu_seconds())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--full"], ["--chain"]):
        raise SystemExit("enable assertions, --full for prize-size pairs or --chain for short chains")
    run(bool(sys.argv[1:]), sys.argv[1:] == ["--chain"])
