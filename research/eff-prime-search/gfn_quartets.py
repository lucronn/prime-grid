"""Build or reproduce the trial-factor ledger for 8,214,570 Proth numbers.

Place the compiled gfn_quartets.cpp executable named quartets in the output
directory. Use --record for the first run, then omit it to compare the ledger.
"""
import argparse
from array import array
from decimal import Decimal, localcontext
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, isqrt, prod
from pathlib import Path
import subprocess
import sys
import time

from cofactor_screen import require

L = 1 << 22
COUNT = 120
SIZE = comb(COUNT, 4)


def axes():
    values = []
    for p in range(5, 1024, 2):
        if any(p % r == 0 for r in range(3, isqrt(p)+1, 2)):
            continue
        scale = 1024
        while scale*p < 912987:
            scale *= 2
        require(p < scale and p % 3, "axis fails Proth condition")
        values.append(p*scale)
    return sorted(values)[:COUNT]


def digits(b):
    with localcontext() as ctx:
        ctx.prec = 55
        exponent = Decimal(b).log10()*L
        require(Decimal("1e-40") < exponent % 1 < 1-Decimal("1e-40"), "ambiguous size")
        return int(exponent)+1


def progression(bound, stride=2*L):
    """Sieve primes q = stride*t+1 with an even stride above sqrt(bound)."""
    limit = isqrt(bound-1)
    require(limit < stride and stride % 2 == 0, "invalid trial progression")
    primes = bytearray([1])*(limit+1)
    size = (bound-2)//stride+1
    keep = bytearray([1])*size
    keep[0] = 0
    for p in range(3, limit+1, 2):
        if not primes[p]:
            continue
        if p*p <= limit:
            primes[p*p::2*p] = bytes(len(range(p*p, limit+1, 2*p)))
        if stride % p == 0:
            continue
        first = -pow(stride, -1, p) % p
        if first < size:
            keep[first::p] = bytes(len(range(first, size, p)))
    return [stride*t+1 for t, ok in enumerate(keep) if ok]


def check_sample(values, primes, factors):
    # For all quartets from the first 20 axes, independently enumerate every
    # match. Match single powers against inverse triples via the opposite split.
    n = 20
    first = [0]*comb(n, 4)
    for q in primes:
        powers = [pow(x, L, q) for x in values[:n]]
        inverse = [pow(v, -1, q) for v in powers]
        seen = {}
        for j in range(1, n-2):
            seen.setdefault(powers[j-1], []).append(j-1)
            for k in range(j+1, n-1):
                pair = -inverse[j]*inverse[k] % q
                for l in range(k+1, n):
                    for i in seen.get(pair*inverse[l] % q, ()):
                        r = comb(l, 4)+comb(k, 3)+comb(j, 2)+i
                        if not first[r]:
                            first[r] = (q-1)//(2*L)
    require(list(factors[:len(first)]) == first, "independent factor list differs")
    for i, j, k, l in combinations(range(n), 4):
        r = comb(l, 4)+comb(k, 3)+comb(j, 2)+i
        if first[r]:
            q = first[r]*2*L+1
            b = values[i]*values[j]*values[k]*values[l]
            require(pow(b, L, q) == q-1, "bad direct power")
    return dict(candidates=len(first), excluded=len(first)-first.count(0))


def candidate(values, rank):
    original = rank
    indices = []
    for n in (4, 3, 2, 1):
        i = max(j for j in range(COUNT) if comb(j, n) <= rank)
        indices.append(i)
        rank -= comb(i, n)
    require(rank == 0 and indices == sorted(set(indices), reverse=True), "bad quartet rank")
    b = prod(values[i] for i in indices)
    return dict(rank=original, indices=indices[::-1], B=b, digits=digits(b))


def evaluate(root, bound):
    start = time.monotonic()
    values = axes()
    low, high = candidate(values, 0), candidate(values, SIZE-1)
    require(low["digits"] >= 100_000_000 and high["digits"] < 104_000_000, "size outside target")
    primes = progression(bound)
    require(sum(q < 1 << 40 for q in primes) == 9748, "unexpected progression size")
    payload = " ".join(map(str, values+primes)).encode()
    run = subprocess.run([root/"quartets"], input=payload, stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, timeout=45)
    require(run.returncode == 0, run.stderr.decode())
    driver = time.monotonic()-start
    samples = []
    lines = run.stderr.decode().splitlines()
    for line in lines[:2]:
        name, scan, join, hits = line.split()
        require(name == "sample" and float(join) > 0 and int(hits) > 0, "missing timing")
        samples.append(dict(scan=float(scan), join=float(join), hits=int(hits)))
    tag, elapsed, matches, excluded = lines[2].split()
    check, verify = lines[3].split()
    require(tag == "sieve" and check == "verify" and len(lines) == 4, "incomplete result")
    require(samples[0]["hits"] == samples[1]["hits"], "control changed between runs")
    factors = array("I")
    factors.frombytes(run.stdout)
    require(len(factors) == SIZE and factors.itemsize == 4, "wrong ledger length")
    remaining = factors.count(0)
    require(remaining+int(excluded) == SIZE, "exclusion count differs")
    if sys.byteorder != "little":
        factors.byteswap()
    data = factors.tobytes()
    if sys.byteorder != "little":
        factors.byteswap()
    # For the larger interval keep the same first 9,748 controls and
    # check that the broader sieve preserves every earlier divisor.
    if bound > 1 << 40:
        initial = array("I")
        initial.frombytes(gzip.decompress((root/"factors.u32le.gz").read_bytes()))
        if sys.byteorder != "little":
            initial.byteswap()
        require(len(initial) == SIZE and all((t if t < 1 << 17 else 0) == old
                for t, old in zip(factors, initial)), "earlier interval differs")
        control = check_sample(values, primes[:9748], initial)
    else:
        control = check_sample(values, primes, factors)
    survivor = candidate(values, factors.index(0))
    first_hit = next(i for i, t in enumerate(factors) if t)
    example = candidate(values, first_hit)
    example["q"] = 2*L*factors[first_hit]+1
    require(pow(example["B"], L, example["q"]) == example["q"]-1, "bad example")
    ratio = sum(t["scan"] for t in samples)/sum(t["join"] for t in samples)
    model = prod(1-L/(q-1) for q in primes)
    result = dict(L=L, axes=values, first=low, last=high, total=SIZE, excluded=int(excluded),
                  unclassified=remaining, all_hits=int(matches), trial_primes=len(primes),
                  exclusive_bound=bound, uniform_residue_survival=model,
                  independent=control, example=example, first_unresolved=survivor,
                  factor_sha256=sha256(data).hexdigest(), input_sha256=sha256(payload).hexdigest())
    timing = dict(sample_primes=32, sample_seconds=samples, ratio=ratio, sieve_seconds=float(elapsed),
                  verify_seconds=float(verify), driver_seconds=driver, with_replay_seconds=time.monotonic()-start)
    return data, result, timing


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--bits", type=int, choices=(40, 44), default=40)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    folder = args.directory.resolve()
    prefix = "" if args.bits == 40 else "through44-"
    ledger = folder/(prefix+"factors.u32le.gz")
    summary = folder/(prefix+"summary.json")
    data, result, timing = evaluate(folder, 1 << args.bits)
    if args.record:
        if not ledger.exists():
            with ledger.open("xb") as stream:
                stream.write(gzip.compress(data, compresslevel=1, mtime=0))
        require(gzip.decompress(ledger.read_bytes()) == data, "existing ledger differs")
        with summary.open("x") as stream:
            json.dump(dict(result=result, timing=timing), stream, indent=2)
    else:
        require(json.loads(summary.read_bytes())["result"] == result, "result changed")
        require(gzip.decompress(ledger.read_bytes()) == data, "ledger mismatch")
    print({k: v for k, v in result.items() if k != "axes"})
    print(timing)
