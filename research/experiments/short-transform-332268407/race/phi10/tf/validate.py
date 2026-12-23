"""Verify the logged T4 sieve intervals, hit factors and CPU comparison counts."""
from functools import cache
from hashlib import sha256
import json
from math import gcd, isclose, isfinite, isqrt
import sys

from trial import HERE, STRIDE, bundle, hashes, inputs, require

WIDTH = 8192
PRIMES = [p for p in range(3, WIDTH, 2)
          if STRIDE % p and all(p % d for d in range(3, isqrt(p)+1, 2))]
STRIKES = [(p, -pow(STRIDE, -1, p) % p) for p in PRIMES]


def load(path):
    return json.loads((HERE / path).read_bytes())


def boundary(bits):
    # First k for which q >= 2^bits.
    return ((1 << bits) - 1 + STRIDE - 1) // STRIDE


def hit(base, k):
    q = k * STRIDE + 1
    x = pow(base, 1 << 20, q)
    require(pow(x, 5, q) == q-1, "invalid power match")
    divisor = gcd(q, x**4 - x**3 + x*x - x + 1)
    if divisor > 1:
        value = pow(base, 1 << 20, divisor)
        require((value**4 - value**3 + value*value - value + 1) % divisor == 0,
                "polynomial factor mismatch")
    return divisor


@cache
def quadratic(p):
    return [pow(i, (p-1)//2, p) for i in range(p)]


@cache
def sample_block(start, lo, hi):
    possible = bytearray([1]) * WIDTH
    for p, root in STRIKES:
        offset = (root-start) % p
        possible[offset::p] = bytes(len(range(offset, WIDTH, p)))
    return [(k, k*STRIDE+1) for k in range(max(start, lo), min(start+WIDTH, hi))
            if possible[k-start]]


def audit_count(row, start, lo, hi):
    symbols = [(p, quadratic(p)) for p in row["primes"]]
    count = 0
    for k, q in sample_block(start, lo, hi):
        if sum(sign[q % p] == p-1 for p, sign in symbols) % 2 == k % 2:
            count += 1
    return count


def replay(text, continuation=None):
    cases = list(inputs()) if continuation is None else [continuation]
    require(len(PRIMES)==1026, "wrong sieve limit")
    rows = {row["rank"]: row for row in cases}
    require(len(rows)==len(cases), "duplicate bases")
    lines = iter(text.splitlines())
    controls = 0
    active = []
    for row in cases:
        k = row["control"]
        if not k:
            active.append(row["rank"])
            continue
        start = k // WIDTH * WIDTH
        count = audit_count(row, start, start, start+WIDTH)
        require(next(lines)==f"control {row['rank']} {k} {count}" and
                hit(row["B"], k)==k*STRIDE+1, "wrong control")
        controls += count

    bands, factors, other_hits = [], [], []
    first = 51 if continuation is None else 62
    stats = {rank: dict(rank=rank, bits=first, powers=0, audited=0) for rank in active}

    def band(group, bits):
        lo, hi = boundary(bits-1), boundary(bits)
        samples = [n//WIDTH*WIDTH for n in (lo, (lo+hi)//2, hi-1)]
        kept = []
        total = audited = 0
        for rank in group:
            row = rows[rank]
            record = stats[rank]
            require(record["bits"]==bits-1 and "factor" not in record, "gap in coverage")
            previous = lo-1
            line = next(lines)
            while line.startswith("hit "):
                related, k, divisor = map(int, line.split()[1:])
                require(related==rank and previous < k < hi and hit(row["B"], k)==divisor,
                        "invalid factor")
                previous = k
                item = dict(rank=rank, B=row["B"], bits=bits, k=k, q=STRIDE*k+1)
                if divisor > 1:
                    record.setdefault("factor", divisor)
                    factors.append(dict(**item, factor=divisor))
                else:
                    other_hits.append(item)
                line = next(lines)
            tag, related, powers, checked = line.split()
            powers, checked = int(powers), int(checked)
            expected = sum(audit_count(row, start, lo, hi) for start in samples)
            require(tag=="count" and int(related)==rank and checked==expected and
                    0.06 < powers/(hi-lo) < 0.1, "bad sample or implausible power count")
            record["powers"] += powers
            record["audited"] += checked
            total += powers
            audited += checked
            if "factor" not in record:
                record["bits"] = bits
                kept.append(rank)
        tag, *fields, elapsed = next(lines).split()
        require(tag=="done" and list(map(int,fields))==[bits,lo,hi,len(group),len(kept)]
                and isfinite(float(elapsed)) and float(elapsed)>0, "incorrect band")
        bands.append(dict(bits=bits, lo=lo, hi=hi, tested=group, kept=kept,
                          powers=total, audited=audited, seconds=float(elapsed)))
        return kept

    stop = 62 if continuation is None else 64
    for bits in range(first+1,57):
        if active:
            active = band(active, bits)
    shared = active
    leader = None
    for rank in shared:
        current = [rank]
        for bits in range(max(57,first+1),stop+1):
            current = band(current, bits)
            if not current:
                break
        if current:
            leader = rank
            break
    terminal = "exhausted" if leader is None else f"survivor {leader} {stop}"
    require(list(lines)==[terminal,"PASS"], "unfinished screen")
    result = dict(leader=leader, factors=factors, other_hits=other_hits,
                  controls=controls, powers=sum(row["powers"] for row in bands),
                  audited=sum(row["audited"] for row in bands),
                  seconds=sum(row["seconds"] for row in bands), candidates=list(stats.values()),
                  bands=bands)
    if continuation is None:
        result["through56"] = shared
    return result


def evaluate(folder=HERE, sources=bundle, parse=replay):
    def read(filename):
        return json.loads((folder / filename).read_bytes())

    data = read("result.json")
    report = data["report"]
    ledger = read("budget.json")
    record, = ledger["history"]
    require(ledger["active"] is None and record["gpu"]=="T4" and record["peak_rate"]<=1.32,
            "runtime mismatch")
    for meter in (record["initial_meter"], record["release_meter"]):
        require(meter["count"]==meter["rate"]==0 and not meter["endpoints"], "assignment active")
    require(isclose((record["released"]-record["started"])*1.32/3600,
                    ledger["elapsed_estimate"]), "elapsed units")
    require(hashes(sources())==read("controls.json")["sources"]==data["sources"]==
            report["sources"]==record["sources"], "changed source")
    require(sha256(data["text"].encode()).hexdigest()==report["digest"], "log changed")
    result = parse(data["text"])
    result.update(estimated_units=ledger["elapsed_estimate"], build_seconds=report["build_seconds"],
                  runtime_seconds=report["seconds"], release_count=record["release_meter"]["count"])
    return result


if __name__=="__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: validate.py [--record]")
    summary = evaluate()
    if sys.argv[1:]:
        with (HERE / "summary.json").open("x") as output:
            json.dump(summary, output, indent=2, allow_nan=False)
            output.write("\n")
    require(load("summary.json")==summary, "summary differs")
    print(json.dumps({k:v for k,v in summary.items() if k not in ("bands","candidates")}, indent=2))
