"""Assemble one bounded Colab T4 trial-factor run. Default to CPU checks only."""
import fcntl
from hashlib import sha256
import json
from math import prod
import os
import signal
import sys

from check_power import HERE, PROJECT, STRIDE, verify
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "cuda"))
from assemble import cut, hashes, require
from launch import ColdStart, controller
sys.path.insert(0, str(PROJECT))
from gfn_quartets import axes, candidate

LIMIT = 180


def inputs():
    rows = json.loads((ROOT / "plans.json").read_bytes())["schedules"]
    trial = json.loads((ROOT / "deeper.json").read_bytes())["result"]["deeper"]
    require(trial["hi"] == 51 and trial["remaining"] == [row["rank"] for row in rows]
            and len(rows) == 27 and len(trial["factors"]) == 7, "wrong depth or ranks")
    values = axes()
    for row in rows + trial["factors"]:
        base = candidate(values, row["rank"])
        require(row["B"] == base["B"] and base["digits"] >= 100_000_000, "different base")
        shift = (base["B"] & -base["B"]).bit_length() - 1
        primes = []
        for i in base["indices"]:
            axis = values[i]
            primes.append(axis // (axis & -axis))
        odd = prod(primes)
        require(odd << shift == base["B"] and odd < 1 << 40 and 0 <= shift <= 63,
                "unsupported base")
        control = 0
        if "q" in row:
            control, rem = divmod(row["q"] - 1, STRIDE)
            require(not rem and 1 << 44 < row["q"] < 1 << 51, "wrong control")
        else:
            require(row["odd_part"] == odd and row["v2"] == shift
                    and row["form"] == 10 and row["digits"] == base["digits"], "schedule differs")
        yield dict(rank=row["rank"], B=base["B"], odd=odd, shift=shift,
                   primes=primes, control=control)


def table():
    records = list(inputs())
    body = ["constexpr U active_count = 27;", "constexpr Input inputs[] = {"]
    for row in records:
        pq = ", ".join(map(str, row["primes"]))
        body.append("    {%d, %dULL, %d, {%s}, %dULL}," %
                    (row["rank"], row["odd"], row["shift"], pq, row["control"]))
    return "\n".join(body + ["};", ""])


def common():
    # The original strike uses the precomputed root of stride*k+1 mod p.
    # Only the row constructor depends on the new stride.
    source = (PROJECT / "quartet_tf.cu").read_text()
    require(sha256(source.encode()).hexdigest() ==
            "fe750673c2a1b07f9f33e60f46014cb9a4e852d61d54f369100274142932fe19", "sieve changed")
    return (cut(source, "#include <cuda_runtime.h>", "constexpr U control") +
            cut(source, "void require(", "// Store one character mask") +
            cut(source, "__device__ U reduce(", "struct Sample") +
            "__device__ void strike(const uint4* rows, U nrows, W first, U lane, U* marked) {\n" +
            cut(source, "    marked[lane] = 0;", "    const U available") + "}\n\n" +
            cut(source, "int jacobi(", "struct Scan"))


def remote():
    # Reuse the original timeout, source authentication and atomic result transfer.
    driver = (ROOT / "cuda/remote.py").read_text()
    return (cut(driver, '"""', "    include = []") +
            '    command(["nvcc","-ccbin",compiler,"-std=c++17","-O3","-arch=sm_75",\n'
            '             "-Xptxas=-v","screen.cu","-o","bench"],40)\n' +
            driver[driver.index("    built = time.monotonic()"):])


def bundle():
    return {"screen.cu": (HERE / "screen.cu").read_text(),
            "phi10_power.cuh": (HERE / "phi10_power.cuh").read_text(),
            "quartet_tf_power.cuh": (PROJECT / "quartet_tf_power.cuh").read_text(),
            "common.cuh": common(), "inputs.h": table(), "remote.py": remote()}


def checked():
    files = bundle()
    compile(files["remote.py"], "remote.py", "exec")
    report = verify()
    digests = hashes(files)
    require(report["header_sha256"] == digests["phi10_power.cuh"] and
            report["quartet_sha256"] == digests["quartet_tf_power.cuh"], "header changed")
    record = dict(sources=digests, cpu=report)
    path = HERE / "controls.json"
    if not path.exists():
        with path.open("x") as out:
            json.dump(record, out, indent=2)
            out.write("\n")
    require(json.loads(path.read_bytes()) == record, "preflight mismatch")
    print(report["cases"], "CPU comparisons", report["known_factors"], "known factors",
          len(controller.encode(files)), "encoded bytes", flush=True)
    return files


def launch(folder, name, count, prepare, runtime):
    require(sys.argv[1:] in ([], ["--run"]), "use --run to submit")
    os.umask(0o077)
    if not sys.argv[1:]:
        prepare()
        return
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda *_: sys.exit(128))
    controller.name = name
    controller.runtime = runtime
    controller.ceiling = 1.32
    controller.interval_count = count
    controller.transport.Colab = ColdStart
    controller.ledger_file = folder / "budget.json"
    controller.result_file = folder / "result.json"
    with (folder / "lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller.run({} if controller.ledger_file.exists() else prepare())


if __name__ == "__main__":
    launch(HERE, "eff-phi10-factor", 11, checked, LIMIT)
