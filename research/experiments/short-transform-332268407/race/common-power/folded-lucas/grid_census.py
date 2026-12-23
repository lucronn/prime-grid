"""Offline PrimeNet cohort reconstruction and finite-population discovery costs."""

import gzip
from hashlib import sha256
import html
import json
from math import expm1, fsum, isqrt, log, log1p
from pathlib import Path
import re
import sys
from time import process_time

import numpy as np
from flint import ctx, fmpz
from grid_census_detect import census, controls

HERE = Path(__file__).resolve().parent
RAW = HERE / "grid_census_20261219"
RACE = HERE.parents[1]
BROAD = RACE / "broad-screen"
sys.path.insert(0, str(BROAD / "refresh-8m"))
from audit import CURRENT, DATA, GAMMA, MINIMUM, STEPS, checked_ms, parse, pm1_model, urls
sys.path.insert(0, str(RACE / "cofactor/reuse/refresh-20261218"))
from replay import records, restore, snapshot, verified_tests

LIMIT = 450_000_000
PLAN = 369_177_120
YEAR = 365*86_400
FILES = json.loads((RAW / "manifest.json").read_bytes())


def read(name):
    info = FILES[name]
    path = RAW / (name.removesuffix(".gz")+".gz")
    raw = gzip.decompress(path.read_bytes())
    assert len(raw) == info["length"] and sha256(raw).hexdigest() == info["sha256"]
    return raw


def bands():
    assert FILES["primenet"]["url"] == "https://www.mersenne.org/primenet/"
    page = read("primenet").decode().split("</nav>")[-1]
    assert 'title="Unfactored and no PRP/LL tests"' in page
    groups = []
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page, re.S | re.I):
        cols = re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.S | re.I)
        data = ["".join(html.unescape(re.sub("<[^>]+>", " ", s)).split()) for s in cols]
        if len(data) != 16 or not data[0].isdigit():
            continue
        nums = [int(s or 0) for s in data]
        assert nums[0] == len(groups)*10**6 and nums[1] == sum(nums[2:8])
        groups.append(nums)
    assert len(groups) == 1000
    return np.array(groups, dtype=np.int64)


def check_results():
    prior, _ = restore()
    updated = {}
    for name, raw in prior.items():
        same = sha256(raw).hexdigest() == FILES[name]["sha256"]
        updated[name] = raw if same else read(name)
    tests = updated["all-prp.csv.gz"]
    old = prior["all-prp.csv.gz"]
    new = set(snapshot.lines(tests))-set(snapshot.lines(old))
    assert new == {787_232_917}
    added = verified_tests(tests).keys()-verified_tests(old).keys()
    assert added == {(332_208_731, 1), (332_208_931, 1), (342_726_971, 1)}
    assert not verified_tests(old).keys()-verified_tests(tests).keys()
    rows = records(tests)
    for p in sorted(new | {p for p, _ in added}):
        cert = FILES[f"proof{p}"]["cert"]
        assert cert["exponent"] == str(p) and cert["num_known_factors"] == "0"
        assert cert["proof_prp"] == "0" and cert["prp_prp_base"] == "3"
        assert cert["prp_PRP_result64_type"] == "1" and fmpz(p).is_prime()
        a, b = cert["proof_type5_res64"], cert["proof_type3_res64"]
        assert cert["prp_PRP_result64"] == a and cert["prp_error_code"].strip() in ("", "00000000")
        assert all(row[3] == a and row[5:7] == ("1","3") for _, row in rows if int(row[0]) == p)
        assert int(a[:14], 16) != 0
        if p in new:
            assert a.endswith("__") and b.endswith("__") and cert["proof_result_state"] == "2"
            continue
        assert cert["proof_sha3_hash"] == cert["cert_sha3_hash"]
        assert cert["cert_result_state"] == "1" and cert["proof_result_state"] == "3"
        carry = (int(b, 16)-9*int(a, 16)) % 2**64
        assert carry <= 8 and verified_tests(tests)[p, 1] == a
        print("Certified exponent, result, reduction", p, a, carry)
    tested = set.union(*(set(snapshot.lines(updated[f"all-{tag}.csv.gz"])) for tag in ("prp","ll","prpcf")))
    assert len(tested) == 3536
    return tested


def range_data():
    sources = urls()
    for key in ("short.csv", "deep.csv", "pm1.csv", "tf96.csv", "tf97.csv", "tf98.csv", "tf99.csv"):
        assert FILES[key]["url"] == sources[key]
    assert all(not read(f"tf{b}.csv").strip() for b in range(96, 100))
    short = parse(read("short.csv").decode(), 334_199_999, 1, 95)
    pm = parse(read("pm1.csv").decode(), 999_999_999, 1, 95)
    deep = parse(read("deep.csv").decode(), 999_999_999, 83, 95)
    assert all(v[1] for v in pm.values())
    assert {p:v for p,v in pm.items() if v[0]>=83} == {p:v for p,v in deep.items() if v[1]}
    legacy = short | pm | deep
    assert len(legacy) == 39_201
    assert all(legacy[p] == v for p,v in short.items())
    assert all(bool(FILES[f"assignment{p}"]["work"]) == (p not in legacy)
               for p in (332237359,332237557,999990347,337223773,332268407,332237713))
    query = sources["deep.csv"].replace("bits_lo=83", "bits_lo=77").replace("999999999", "449999999")
    assert FILES["tf77.csv"]["url"] == query
    high = parse(read("tf77.csv").decode(), LIMIT-1, 77, 95)
    assert {p:v for p,v in high.items() if p<334200000} == {p:v for p,v in short.items() if v[0]>=77}
    assert {p:v for p,v in high.items() if v[0]>=83} == {p:v for p,v in deep.items() if p<LIMIT}
    assert {p:v for p,v in high.items() if v[1]} == {p:v for p,v in pm.items() if v[0]>=77 and p<LIMIT}

    # Low-depth pages overlap by one row at the first server limit.
    query = sources["short.csv"].replace("bits_hi=95", "bits_hi=76")
    first = 334_200_000
    previous = None
    blocks = [np.array(sorted(short | high), dtype=np.int64)]
    depth = [np.array([(short if p < first else high)[p][0] for p in blocks[0]], dtype=np.int16)]
    low_pm = {}
    for name in sorted(k for k in FILES if k.startswith("rows")):
        url = FILES[name]["url"]
        last = int(re.search(r"exp_hi=(\d+)", url).group(1))
        assert url == query.replace("332192807",str(first)).replace("334199999",str(last))
        raw = read(name)
        limited = raw.endswith(b"Query results limited to 100,000 rows")
        body = raw.partition(b"\r\n\r\n")[0].decode()
        entries = parse(body, last, 1, 76)
        labels = np.fromiter(entries, dtype=np.int64)
        assert labels[0]>=first and (np.diff(labels)>0).all()
        if previous is not None:
            assert (int(labels[0]), entries[labels[0]]) == previous
            del entries[int(labels[0])]
            labels = labels[1:]
        if limited:
            assert len(entries) == 100_000
            first = int(labels[-1])
            previous = (first, entries[first])
        else:
            first = last+1
            previous = None
        low_pm.update((p,v) for p,v in entries.items() if v[1])
        blocks.append(labels)
        depth.append(np.fromiter((v[0] for v in entries.values()), dtype=np.int16))
    assert first == LIMIT and previous is None
    assert low_pm == {p:v for p,v in pm.items() if 334_200_000<=p<LIMIT and v[0]<=76}
    numbers = np.concatenate(blocks)
    bits = np.concatenate(depth)
    order = numbers.argsort()
    numbers, bits = numbers[order], bits[order]
    assert (np.diff(numbers)>0).all() and numbers[0] >= MINIMUM and numbers[-1]<LIMIT
    assert set(np.intersect1d(numbers, list(legacy))) == {p for p in legacy if p<LIMIT}
    return numbers, bits, legacy, pm


def check_labels(numbers, table):
    # Independent segmented prime sieve and per-band status totals.
    primes = [q for q in range(2, isqrt(LIMIT)+1) if fmpz(q).is_prime()]
    for j in range(332, LIMIT//10**6):
        start = j*10**6
        lo, hi = numbers.searchsorted([start, start+10**6])
        flags = np.ones(10**6, dtype=bool)
        for q in primes:
            flags[(-start)%q::q] = False
        assert flags.sum() == table[j,1]
        assert flags[numbers[lo:hi]-start].all()
        assert hi-lo <= table[j,7]
    print("Population, exponents at the measured plan size, table totals by status",
          len(numbers), int((numbers<=PLAN).sum()), table[332:450,1:8].sum(axis=0).tolist())
    digest = sha256(numbers.astype("<u4").tobytes()).hexdigest()
    assert digest == "6d3584f0e5adedec08ca25e05ea7242ab0141c9549325e6f58b749ba72dda358"
    print("Sorted uint32 exponent SHA-256", digest)


def extended_labels(numbers, bits, legacy):
    # Cover all rows that could beat the marginal score in either ordering.
    query = urls()["deep.csv"].replace("bits_lo=83", "bits_lo=78")
    query = query.replace("332192807","450000000").replace("999999999","479999999")
    assert FILES["tail78.csv"]["url"] == query
    more = parse(read("tail78.csv").decode(),479_999_999,78,95)
    assert min(more) >= LIMIT and len(more.keys()-legacy.keys()) == 234
    assert {p:v for p,v in more.items() if v[1] or v[0]>=83} == {
        p:v for p,v in legacy.items() if LIMIT<=p<480_000_000 and v[0]>=78}
    extended = legacy | more
    tail = sorted(p for p in extended if p >= LIMIT)
    assert all(fmpz(p).is_prime() for p in tail)
    labels = np.concatenate((numbers, np.array(tail, dtype=np.int64)))
    levels = np.concatenate((bits, np.array([extended[p][0] for p in tail], dtype=np.int16)))
    return labels, levels


def schedule(numbers, bits, legacy, pm):
    model = DATA / "pm1prob.c"
    assert sha256(model.read_bytes()).hexdigest() == json.loads(
        (DATA / "effort-ranking.json").read_bytes())["pm1_source_sha256"]
    survive = pm1_model(model)
    survival = {p:survive(p,*v) for p,v in pm.items()}
    old = [(v[0]-1)/(GAMMA*p*survival.get(p,1)) for p,v in legacy.items()]
    print("Old filters, expected hits and independent probability", fsum(old),
          -expm1(fsum(log1p(-q) for q in old)))
    timing = checked_ms()
    plan = json.loads((BROAD/"cuda/summary.json").read_bytes())
    assert any(row["plan"] == timing["plan"] and row["max_exp"] == PLAN and
               row["exponent"] == timing["p"] for row in plan["trials"])
    step = timing["checked_ms"]/1000
    print("Measured seconds per step and 365-day step budget", step, int(YEAR/step))
    labels, levels = extended_labels(numbers, bits, legacy)
    probs = (levels-1)/(GAMMA*labels)
    for p, s in survival.items():
        i = labels.searchsorted(p)
        assert labels[i] == p and 0 < s <= 1
        probs[i] /= s
    costs = labels.copy()
    assert CURRENT in labels
    costs[labels.searchsorted(CURRENT)] -= STEPS
    hazard = -np.log1p(-probs)
    plan_stop = labels.searchsorted(PLAN, side="right")
    for n in (plan_stop, len(numbers), len(labels)):
        print("Through label, count, expected hits, independent odds, T4-years",
              labels[n-1], n, probs[:n].sum(), -expm1(-hazard[:n].sum()), costs[:n].sum()*step/YEAR)
    print("Active candidate, modeled odds and remaining steps",
          CURRENT, 1/probs[labels.searchsorted(CURRENT)], costs[labels.searchsorted(CURRENT)])
    for name, value in (("independent",hazard), ("union",probs)):
        goal = log(2) if name == "independent" else .5
        for metric in ("steps", "tests"):
            expense = costs if metric == "steps" else 1
            efficiency = value/expense
            missing = 0
            for p, depth in ((LIMIT,77), (480_000_000,82)):
                prob = (depth-1)/(GAMMA*p)
                value_cap = -log1p(-prob) if name == "independent" else prob
                missing = max(missing, value_cap/p if metric == "steps" else value_cap)
            order = np.argsort(-efficiency)
            used = value[order].cumsum()
            cut = int(used.searchsorted(goal))
            # Use accurate summation for the crossing even after millions of additions.
            start = fsum(value[order[:cut]])
            fraction = (goal-start)/value[order[cut]]
            assert 0 < fraction <= 1
            assert missing < efficiency[order[cut]]
            selected = order[:cut+1]
            base = int(costs[order[:cut]].sum())
            minimum = base+fraction*int(costs[order[cut]])
            last = int(labels[order[cut]])
            print(name, metric, "whole labels, next fraction, last, largest p, absent/boundary rate",
                  cut, fraction, last, int(labels[selected].max()), missing/efficiency[order[cut]])
            if metric == "steps":
                assert costs[order[cut]] == last
                print("LP and rounded schedule, whole-step budget, seconds per test",
                      minimum*step/YEAR, (base+last)*step/YEAR, minimum, YEAR/(cut+1))
                if name == "independent":
                    print("First 14 by hazard per step", labels[order[:14]].tolist(),
                          costs[order[:14]].sum()*step/86400, -expm1(-used[13]))
                    elapsed = costs[order].cumsum()
                    for gain in (1,10,100,1000,10000,110000,111000,150000):
                        k = int(elapsed.searchsorted(YEAR*gain/step))
                        partial = (YEAR*gain/step-int(elapsed[k-1]))/costs[order[k]]
                        risk = used[k-1]+partial*hazard[order[k]]
                        print("Speed, whole tests, upper chance, required hazard gain",
                              gain,k,-expm1(-risk),log(2)/risk)
                    del elapsed
            else:
                assert costs[order[:14]].sum()*step <= YEAR < 15*(MINIMUM-STEPS)*step
                print("First 14 by odds", labels[order[:14]].tolist(),
                      costs[order[:14]].sum()*step/86400, -expm1(-hazard[order[:14]].sum()))
        del order, used, selected, efficiency
    return probs[:len(numbers)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    t0 = process_time()
    table = bands()
    complete = check_results()
    labels, levels, listed, pm = range_data()
    assert not np.intersect1d(labels,list(complete)).size
    assert not set(listed).intersection(complete)
    check_labels(labels, table)
    probabilities = schedule(labels, levels, listed, pm)
    controls()
    census(labels, probabilities)
    print("CPU seconds", round(process_time()-t0, 3))
