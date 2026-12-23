"""CPU reference for 16 equal q intervals spanning 2^74 <= q < 2^75.

Use nice -n 18 python3 -B ledger.py to replay. Each endpoint in the
lookup API is an inclusive k for q = 2 P k + 1. The every-64th-class
benchmark samples only the paired sieve. Its parent interval's separate
exception count and sum are available from lookup().
"""
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "b74"
LEDGER = HERE / "counts.json"
EXPECTED = "1f84aa0fae836f31bdf89771151831f8fbcfec282a0bb8dbdee64b791648a45a"
spec = spec_from_file_location("counts74", PRIOR / "counts.py")
prev = module_from_spec(spec)
spec.loader.exec_module(prev)
P, B1, B2, WHEEL = prev.P, prev.B1, prev.B2, prev.WHEEL
WIDTH = 65536
WIDTHS = (WIDTH,)
require = prev.require


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def interval(i):
    """Inclusive k endpoints for zero-based slice i."""
    require(0 <= i < 16, "invalid slice")
    return prev.interval((16+i) << 70, (17+i) << 70)


def calculate():
    control_path = HERE.parents[1] / "b70/controls.py"
    controls = runpy.run_path(str(control_path))
    require([controls[k] for k in ("P", "B1", "B2", "WHEEL")] == [P, B1, B2, WHEEL],
            "reference parameters changed")
    old = prev._ledger()
    audit = json.loads((PRIOR / "audit.json").read_bytes())
    first, last = prev.interval(1 << 74, 1 << 75)
    require(audit["upper"] == 1 << 74 and audit["last"]+1 == first and not audit["hits"]
            and audit["result_sha256"] == digest(PRIOR / "result.json"), "prior range changed")
    history = old["slices"][0]
    exceptions = prev.excessive_powers(controls["primes_through"], history["first"], last)

    def count(lo, hi):
        number, total = exceptions(lo, hi)
        blocks, positions, max_m = prev.paired(lo, hi)
        return dict(first=lo, last=hi, exception_count=number, exception_sum=total,
                    blocks=blocks, positions=positions, max_m=max_m)

    for reference in (history, old["slices"][-1]):
        require(count(reference["first"], reference["last"]) == reference,
                "historical count mismatch")
    historical = prev.representative_counts(history["first"], history["last"])
    require(historical == old["representative"], "historical class mismatch")
    parts = [count(*interval(i)) for i in range(16)]
    endpoint = first
    for i, row in enumerate(parts, 16):
        lo, hi = row["first"], row["last"]
        require(lo == endpoint and 2*P*(lo-1)+1 < i<<70 <= 2*P*lo+1 and
                2*P*hi+1 < (i+1)<<70 <= 2*P*(hi+1)+1, "invalid boundary")
        endpoint = hi+1
    require(endpoint == last+1, "incomplete interval")
    combined = count(first, last)
    totals = {key: sum(r[key] for r in parts) for key in prev.ADDITIVE}
    require(all(totals[key] == combined[key] for key in prev.ADDITIVE), "split mismatch")
    require(totals["positions"] == 3_379_548_548_381, "changed marginal count")
    # Splitting each class at the 16 slice boundaries adds partially filled blocks.
    totals["blocks"] = sum(row["blocks"][str(WIDTH)] for row in parts)
    representative = prev.representative_counts(*interval(0))
    return dict(p=P, b1=B1, b2=B2, wheel=WHEEL, width=WIDTH, slices=parts, combined=combined,
                totals=totals, history=history, historical=historical, representative=representative,
                hashes={"b70/controls.py": digest(control_path), "b74/counts.py": digest(PRIOR/"counts.py"),
                        "b74/counts.json": prev.EXPECTED, "b74/audit.json": digest(PRIOR/"audit.json")})


@lru_cache(maxsize=1)
def _ledger():
    raw = LEDGER.read_bytes()
    require(sha256(raw).hexdigest() == EXPECTED, "unverified count ledger")
    return json.loads(raw)


def lookup(first, last, width):
    """Exception count, sum of exceptional k, blocks, positions, largest m."""
    require(width in WIDTHS, "unsupported width")
    data = _ledger()
    for row in (*data["slices"], data["history"], data["combined"]):
        if (first, last) == (row["first"], row["last"]):
            return (row["exception_count"], row["exception_sum"], row["blocks"][str(width)],
                    row["positions"], row["max_m"])
    raise ValueError("unknown interval")


def representative(width):
    """Every 64th admissible class of slice zero, in scheduling order."""
    require(width in WIDTHS, "unsupported width")
    row = _ledger()["representative"]
    return row["blocks"][str(width)], row["positions"], row["max_m"]


def historical(width):
    """The same benchmark using the first slice of the prior band."""
    require(width in WIDTHS, "unsupported width")
    row = _ledger()["historical"]
    return row["blocks"][str(width)], row["positions"], row["max_m"]


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: ledger.py [--record]")
    data = calculate()
    if sys.argv[1:]:
        with LEDGER.open("x") as stream:
            json.dump(data, stream, indent=2)
            stream.write("\n")
    else:
        require(data == _ledger(), "replay mismatch")
    print(digest(LEDGER))
    print(data["totals"])
    print(data["representative"])
