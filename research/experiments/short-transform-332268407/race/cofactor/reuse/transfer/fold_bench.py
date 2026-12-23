"""Time the incremental quotient calculation given ordinary PRP checkpoints."""

from hashlib import sha256
import json
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
from time import perf_counter

import gmpy2 as g
from fold import schedule, indices, accumulate, finish
from phase import phase


def bench(p):
    modulus = (g.mpz(1) << p)-1
    exponent = (modulus-1)//(2*p)
    steps, tail = schedule(p, 4)
    targets = set(indices(steps))
    raw = []
    start = perf_counter()
    x = g.mpz(3)
    for i in range(p):
        if i in targets:
            raw.append((i, x))
        x = g.square(x) % modulus
    seed_time = perf_counter()-start
    widths = (p+7)//8
    elapsed = {"direct": [], "checkpoints": []}
    outcomes = set()
    for method in ("direct", "checkpoints", "checkpoints", "direct"):
        start = perf_counter()
        if method == "direct":
            y = g.powmod(3, exponent, modulus)
        else:
            selected, last = schedule(p, 4)
            assert last == tail and selected == steps
            state = accumulate(selected, raw, modulus)
            y = finish(p, selected, last, state, x)
        elapsed[method].append(perf_counter()-start)
        outcomes.add(y)
    assert len(outcomes) == 1
    # Independent Lucas–Lehmer control using the Mersenne folding reduction.
    value = g.mpz(4)
    for _ in range(p-2):
        square = g.square(value)
        value = (square & modulus) + (square >> p) - 2
        if value < 0:
            value += modulus
        if value >= modulus:
            value -= modulus
    assert (value == 0) == (p == 21701)
    assert (y == modulus-(1 << phase(p))) == (value == 0)
    return dict(p=p, inputs=len(raw), seed_seconds=seed_time, is_prime=value == 0,
                seconds=elapsed, ratio=median(elapsed["direct"])/median(elapsed["checkpoints"]),
                y_sha256=sha256(y.to_bytes(widths, "big")).hexdigest())


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    cpu = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    result = dict(cpu=cpu, machine=platform.machine(), gmp=g.mp_version(), gmpy2=g.version(),
                  examples=[bench(21701), bench(21713)])
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    recorded = json.loads(path.read_bytes())
    for new, old in zip(result["examples"], recorded["examples"], strict=True):
        assert all(new[key] == old[key] for key in ("p", "inputs", "is_prime", "y_sha256"))
    print(result)


if __name__ == "__main__":
    main()
