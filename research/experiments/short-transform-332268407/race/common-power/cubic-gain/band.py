"""Collect new factors and check certificates using the original norm at q²."""
from pathlib import Path
import json
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "cubic-period"))
from period import check

START = 1 << 36
BOUND = 1 << 46
D = 1 << 19
M = 12*D


def inputs():
    source = json.loads((HERE.parent/"leading-sparse"/"result.json").read_bytes())["screen"]
    removed = {w for w, _ in source["eliminated_with_divisor"]}
    chosen = [w for w in range(source["w_first"], source["w_last"]+1, 2) if w not in removed]
    check(len(chosen) == 94 and source["D"] == D and source["t"] == 149, "source")
    check(source["bound"] == START and source["prime_progression_step"] == M, "cutoff")
    return chosen


def scan():
    chosen = inputs()
    with TemporaryDirectory() as temp:
        executable = Path(temp) / "band"
        subprocess.run(["rtk", "proxy", "c++", "-std=c++17", "-O3", str(HERE/"band.cpp"),
                        "-o", str(executable)], check=True)
        data = "\n".join(map(str, chosen)) + "\n"
        output = subprocess.check_output([str(executable)], input=data, text=True)
    pairs = [list(map(int, row.split())) for row in output.splitlines()]
    sentinel, count = pairs.pop()
    check(sentinel == 0 and count > 0, "partial scan")
    factors = []
    rejected = set()
    for w, q in pairs:
        check(w in chosen and START < q <= BOUND and q % M == 1, "invalid index or modulus")
        check(fmpz(q).is_prime(), "nonprime factor")
        x = pow(3**149 * w*w, D, q*q)
        n = (x*x-x+1) % (q*q)
        check(n % q == 0 and pow(x, 3, q) == q-1 and x % q != q-1, "false hit")
        factors.append(dict(w=w, q=q, quotient_mod_q=n//q))
        rejected.add(w)
    return dict(low_exclusive=START, high_inclusive=BOUND, primes=count, inputs=len(chosen),
                rejected=len(rejected), factors=factors,
                survivors=[w for w in chosen if w not in rejected])


if __name__ == "__main__":
    report = scan()
    path = HERE / "band.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == report, "factor record changed")
    print({k: v for k, v in report.items() if k not in ("survivors", "factors")})
    print(len(report["factors"]), "factors", report["factors"][:2])
