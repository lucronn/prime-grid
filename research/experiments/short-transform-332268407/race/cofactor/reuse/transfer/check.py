"""Offline checks of the archived powers and the simultaneous Proth family."""

import csv
import gzip
import json
import sys
from hashlib import sha256
from io import StringIO
from math import gcd, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE.parents[1] / "wide/b73/snapshot"
POOL = HERE.parents[2] / "common-power"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def archive():
    reports = json.loads((SNAPSHOT / "delta.json").read_bytes())["reports"]
    parents = set()
    sources = {}
    for kind in ("prp", "ll", "prpcf"):
        filename = f"all-{kind}.csv.gz"
        payload = gzip.decompress((SNAPSHOT / filename).read_bytes())
        digest = sha256(payload).hexdigest()
        require(digest == reports[filename]["sha256"], "changed snapshot")
        rows = [row for row in csv.reader(StringIO(payload.decode())) if row and row[0].isdigit()]
        exponents = {int(row[0]) for row in rows}
        sources[kind] = dict(rows=len(rows), exponents=len(exponents), sha256=digest)
        if kind == "ll":
            words = [row[3] for row in rows]
            require(all(len(word) == 16 and int(word.replace("_", "0"), 16) for word in words),
                    "no visible nonzero LL digit")
            sources[kind]["partially_masked"] = sum("_" in word for word in words)
        parents.update(exponents)

    require(len(parents) == 3532, "archive size")
    require(all(p >= 5 and gcd(p, 6) == 1 for p in parents), "exponent hypotheses")
    bound = max((2*p - 1)//7 for p in parents)
    return dict(sources=sources, parents=len(parents), largest_p=max(parents), bound=bound)


def family(bound):
    report = json.loads((POOL / "pool.json").read_bytes())
    design, native = report["design"], report["native"]
    m, a, size = design["m"], design["a"], design["count"]
    require((m, a, size) == (332_192_752, 5**24, 1 << 27), "Proth parameters")
    # The conditions apply to every index in the progression, including
    # every set bit of the saved survivor bitmap.
    require(m % 2 == 0 and a % 6 == 1 and m > bound, "parity or timing")
    require((a*(6*size-5)).bit_length() <= m, "Proth size condition")
    require((1 + a*pow(2, m, 12)) % 12 == 5, "wrong quadratic character")
    with (POOL / "candidates.bits").open("rb") as stream:
        stream.seek(size//8)
        digest = sha256()
        kept = 0
        while block := stream.read(1 << 20):
            digest.update(block)
            kept += int.from_bytes(block, "little").bit_count()
        require(stream.tell() == size//4, "bitmap length")
    require(digest.hexdigest() == native["kept_sha256"] and kept == native["kept"],
            "changed survivor mask")
    return dict(m=m, a=a, progression_size=size, kept=kept, kept_sha256=digest.hexdigest(),
                sign_time=m-1, required_order_v2=m, gap=m-bound, max_lag=m-1-bound)


def v2(n):
    return (n & -n).bit_length() - 1


def divisor_controls():
    cases = proper = 0
    attained = []
    for p in range(5, 44):
        if gcd(p, 6) != 1:
            continue
        parent = (1 << p) - 1
        for d in range(1, isqrt(parent)+1, 2):
            if parent % d:
                continue
            for q in {d, parent//d} - {1}:
                cases += 1
                require(7*v2(q-1) < 2*p, "minus bound")
                if 7*v2(q-1) == 2*p-1:
                    attained.append([p, q])
                if q < parent:
                    proper += 1
                    require(7*v2(q+1) < 2*p, "plus bound")
    require([11, 89] in attained, "missing sharp example")
    for p, q in ((9, 73), (10, 33)):
        require(((1 << p)-1) % q == 0 and 7*v2(q-1) >= 2*p, "excluded case")
    return dict(minus=cases, plus=proper, equality_7s_2p_minus_1=sorted(attained))


def order(n):
    return next(e for e in range(1, n) if pow(3, e, n) == 1)


def mapping_controls():
    # Test whether assigning outputs to equal inputs is consistent over
    # a full joint period, independently of the order-divisibility test.
    possible = impossible = 0
    for sources in ((31,), (127,), (31, 127)):
        period = lcm(*(order(n) for n in sources))
        inputs = [tuple(pow(3, e, n) for n in sources) for e in range(period)]
        for target in range(2, 100):
            if target % 3 == 0:
                continue
            length = order(target)
            mapping = {}
            consistent = True
            for e in range(lcm(period, length)):
                key = inputs[e % period]
                output = pow(3, e, target)
                if mapping.setdefault(key, output) != output:
                    consistent = False
                    break
            require(consistent == (period % length == 0), "transfer criterion")
            if consistent:
                possible += 1
            else:
                impossible += 1
    return dict(possible=possible, impossible=impossible)


def state(t):
    trace = 4
    for _ in range(t):
        trace = (trace*trace - 2) % 2047
    # Include a nonunit base modulo 2047 = 23 * 89.
    return pow(3, 1 << t, 31), pow(3, 1 << t, 2047), pow(23, 1 << t, 2047), trace


def collision_controls():
    bound = (2*11 - 1)//7
    period = next(d for d in range(1, 1000) if state(bound+d) == state(bound))
    common = 25*lcm(1, 7, 13)
    hits = []
    tests = 0
    for m in range(10, 22, 2):
        t = m-1
        for lag in range(t-bound+1):
            require(state(t-lag) == state(t+period-lag), "lagged state changed")
        for u in (1, 7, 13):
            n = (25*u << m) + 1
            prime = all(n % d for d in range(2, isqrt(n)+1))
            first = pow(3, common << t, n)
            later = pow(3, common << (t+period), n)
            require((first == n-1) == prime, "Proth mismatch")
            if prime:
                require(later == 1, "expected opposite sign")
                hits.append(n)
            tests += 1
    require(hits and len(hits) < tests, "no contrast in toy family")
    return dict(source_period=period, tests=tests, prime_collisions=hits)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "use --record or no option")
    source = archive()
    results = dict(archive=source, family=family(source["bound"]), divisors=divisor_controls(),
                   maps=mapping_controls(), collisions=collision_controls())
    report = HERE / "checks.json"
    if sys.argv[1:]:
        with report.open("x") as stream:
            json.dump(results, stream, indent=2)
            stream.write("\n")
    require(json.loads(report.read_bytes()) == results, "changed results")
    print(json.dumps(results, indent=2))
