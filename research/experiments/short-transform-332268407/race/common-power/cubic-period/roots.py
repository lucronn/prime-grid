"""Collapse the entry gcd tests of every aligned triple run to one common prime set."""
from collections import Counter
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz
from period import check

HERE = Path(__file__).resolve().parent
MAX_LENGTH = 81_264_640
LIMIT = 4*MAX_LENGTH+3
M = 12 << 19
BOUND = 1 << 36


def prime_roots():
    with TemporaryDirectory() as temp:
        executable = Path(temp)/"roots"
        subprocess.run(["rtk", "proxy", "c++", "-O3", "-std=c++17", str(HERE/"roots.cpp"),
                        "-o", str(executable)], check=True)
        output = subprocess.check_output([str(executable)], text=True)
    roots = {}
    for row in output.splitlines():
        t, q = map(int, row.split())
        check(1 <= t <= LIMIT and t % 2 and q > BOUND and q % M == 1, "range")
        check((t*t+3) % q == 0, "wrong root")
        if fmpz(q).is_prime():
            check(q not in roots, "repeated root")
            roots[q] = t
    return roots


def scan():
    source = json.loads((HERE.parent/"leading-sparse"/"result.json").read_bytes())["screen"]
    d, t = source["D"], source["t"]
    check(M == source["prime_progression_step"] == 12*d and BOUND == source["bound"], "input")
    skipped = {w for w, _ in source["eliminated_with_divisor"]}
    roots = prime_roots()
    primes = sorted(roots)
    product = fmpz(prod(primes))
    lengths = Counter()
    hits = []
    subruns = 0
    for w in range(source["w_first"], source["w_last"]+1, source["w_step"]):
        if w in skipped:
            continue
        length = t*d
        rest = w
        while rest % 3 == 0:
            length += 2*d
            rest //= 3
        lengths[length] += 1
        subruns += length*(length+1)//2
        x = pow(fmpz(3**t*w*w), d, product)
        divisor = int((x*x-x+1).gcd(product))
        # Independent per-prime test with X split into powers of 3 and rest.
        individual = []
        for q in primes:
            z = pow(3, length, q)*pow(rest, 2*d, q) % q
            if (pow(z, 3, q)+1) % q == 0 and z != q-1:
                individual.append(q)
        check(divisor == prod(individual), "factor disagreement")
        if divisor > 1:
            hits.append([w, individual])
    check(max(lengths) == MAX_LENGTH and sum(lengths.values()) == source["survivors"], "lengths")
    digest = sha256(b"".join(q.to_bytes(8, "little") for q in primes)).hexdigest()
    return dict(max_root=LIMIT, bound=BOUND, progression=M,
                lengths={str(k): v for k, v in sorted(lengths.items())}, runs=subruns,
                count=len(roots), sha256=digest, min_prime=primes[0], max_prime=primes[-1],
                hits=hits, prime_roots=[[q, roots[q]] for q in primes])


if __name__ == "__main__":
    report = scan()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(path.read_bytes()), "root record changed")
    print({name: value for name, value in report.items() if name != "prime_roots"})
