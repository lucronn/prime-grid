"""Check paired trial factors for Phi_10 and Phi_12 at B^(2^20).

Run with --record once, then without it to rebuild and compare both ledgers.
The (i,j,k,l) indexing and 120 axes match gfn_quartets.py. Zero means
unresolved. Each other entry t gives the divisor 2^21*t+1.
"""
import argparse
from array import array
from decimal import Decimal, localcontext
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from gfn_quartets import SIZE, axes, candidate, progression, require

HERE = Path(__file__).resolve().parent
M = 1 << 20
BOUND = 1 << 44
FORMS = (10, 12)


def prime_lists():
    groups = {n: set(progression(BOUND, n*M)) for n in FORMS}
    common = groups[10] & groups[12]
    require(common == set(progression(BOUND, 60*M)), "progression overlap mismatch")
    primes = sorted(groups[10] | groups[12])
    counts = dict(tenth=len(groups[10]), twelfth=len(groups[12]), union=len(primes),
                  common=len(common), combined=sum(q >= 1 << 39 for q in common))
    return primes, counts


def build(path):
    subprocess.run(["clang++", "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror",
                    "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
                    HERE/"quartet_cyclotomic.cpp", "-lgmpxx", "-lgmp", "-o", path], check=True)


def trial(exe, mode, payload, counts):
    started = time.monotonic()
    run = subprocess.run([exe, mode], input=payload, capture_output=True, timeout=120)
    elapsed = time.monotonic()-started
    require(run.returncode == 0, run.stderr.decode())
    require(len(run.stdout) == 8*SIZE and sys.byteorder == "little", "bad array format")
    timing, pairs, *totals = [line.split() for line in run.stderr.decode().splitlines()]
    require(timing[0] == "timing" and pairs[0] == "pairs", "missing run statistics")
    expected = counts["tenth"] + counts["twelfth"]
    if mode == "joint":
        expected -= counts["combined"]
    require(int(pairs[1]) == expected, "wrong number of pair searches")
    summary = {}
    for form, (tag, hits, excluded) in zip(FORMS, totals, strict=True):
        require(tag == "result" and 0 < int(excluded) <= int(hits), "bad factor count")
        summary[str(form)] = dict(hits=int(hits), excluded=int(excluded))
    stats = dict(search_seconds=float(timing[1]), gmp_seconds=float(timing[2]),
                 elapsed=elapsed, joins=expected, matches=int(pairs[2]))
    print(mode, stats, summary, flush=True)
    return run.stdout, summary, stats


def residue(form, b, q):
    x = pow(b,M,q)
    if form == 10:
        return ((x-1)*x*(x*x+1)+1) % q
    return (x**4-x*x+1) % q


def example(values, form, rank, factor):
    row = candidate(values, rank)
    b = row["B"]
    # Both forms lie between B^(4M)*(1-2^-M) and B^(4M).
    with localcontext() as ctx:
        ctx.prec = 65
        log = 4*M*Decimal(b).log10()
        eps = Decimal("1e-45")
        require(eps < log % 1 < 1-eps and row["digits"] == int(log)+1, "digit count")
    if factor:
        q = 2*M*factor+1
        require(residue(form,b,q) == 0, "wrong divisor")
        row["q"] = q
    return row


def audit(values, form, data, summary, primes):
    ledger = array('I')
    ledger.frombytes(data)
    require(len(ledger) == SIZE and ledger.count(0)+summary["excluded"] == SIZE, "bad ledger")
    valid = {(q-1)//(2*M) for q in primes if (q-1)%(form*M) == 0}
    require(set(ledger) <= valid | {0}, "entry outside progression")
    first = ledger.index(0)
    hit = next(i for i,t in enumerate(ledger) if t)
    # Independent powers in rank order, without reciprocal matching or
    # the degree-60 projection. Include both survivors and composite inputs.
    ranks = sorted({first, hit, 0, 1, SIZE//3, SIZE//2, SIZE-1})
    for r in ranks:
        b = candidate(values,r)["B"]
        factor = next(((q-1)//(2*M) for q in primes if (q-1)%(form*M) == 0
                       and residue(form,b,q) == 0), 0)
        require(factor == ledger[r], "direct search disagreed")
    return dict(**summary, unresolved=SIZE-summary["excluded"], direct_ranks=ranks,
                first_unresolved=example(values,form,first,0),
                first_divisor=example(values,form,hit,ledger[hit]),
                last=example(values,form,SIZE-1,ledger[-1]), sha256=sha256(data).hexdigest())


def evaluate():
    values = axes()
    primes, counts = prime_lists()
    payload = " ".join(map(str,values+primes)).encode()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"paired"
        build(exe)
        combined, totals, joint = trial(exe,"joint",payload,counts)
        separate, baseline, single = trial(exe,"separate",payload,counts)
        require(combined == separate and totals == baseline, "separate searches differed")
        del separate
    data = {10:combined[:4*SIZE], 12:combined[4*SIZE:]}
    results = {str(n):audit(values,n,data[n],totals[str(n)],primes) for n in FORMS}
    report = dict(m=M, per_form=SIZE, upper_exclusive=BOUND, axes=values, primes=counts,
                  input_sha256=sha256(payload).hexdigest(), results=results)
    return data, report, dict(joint=joint,separate=single)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    root = args.directory.resolve()
    if args.record:
        require(not root.exists(), "output already exists")
    data, result, timing = evaluate()
    if args.record:
        with tempfile.TemporaryDirectory(dir=root.parent) as tmp:
            stage = Path(tmp)/"ledgers"
            stage.mkdir()
            for n, raw in data.items():
                (stage/f"phi{n}.u32le.gz").write_bytes(gzip.compress(raw,compresslevel=1,mtime=0))
            (stage/"summary.json").write_text(json.dumps(dict(result=result,timing=timing),indent=2)+"\n")
            stage.rename(root)
    saved = json.loads((root/"summary.json").read_bytes())
    require(result == saved["result"], "report mismatch")
    for n, raw in data.items():
        require(gzip.decompress((root/f"phi{n}.u32le.gz").read_bytes()) == raw, "ledger mismatch")
    print(json.dumps(result["results"],indent=2))


if __name__ == "__main__":
    main()
