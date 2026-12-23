"""Price the next factor search and check P-1 inputs for the same T4 transform.

The prime-cofactor score conditions on one divisor, treating the residual
as a random number filtered to the same trial depth. Independence and
unknown private work make it an estimate only. No P-1 job is launched.
"""
import csv
from hashlib import sha256
import gzip
import json
from math import exp, fsum, isclose, lcm, log10, log2, prod
from statistics import fmean, median
import sys

import ledger

HERE = ledger.HERE
CF = HERE.parents[1]
ARCHIVE = CF/"reuse/refresh-20261216b"
sys.path.insert(0, str(CF))
from yield_model import datadir, lcm_to, sieve, require
from rank_public_effort import pm1_model, GAMMA


def read(path):
    return json.loads(path.read_bytes())


def lines(name):
    body = gzip.decompress((ARCHIVE/name).read_bytes())
    record = read(ARCHIVE/"delta.json")["reports"][name]
    require(sha256(body).hexdigest() == record["sha256"], "archive mismatch")
    return body.decode().splitlines()


def parents(max_p):
    all_rows = list(csv.DictReader(lines("tf-prp.csv.gz")))
    free = {int(r["Exponent"]):int(r["TF"]) for r in all_rows
            if not r["P-1 B1"] and not r["P-1 B2"] and r["PRP status"] == "1xVerified"}
    require(len(all_rows) == 2624 and len(free) == 52, "updated public effort")
    target = {p:b for p,b in free.items() if p <= max_p}
    title, *rows = lines("all-prp.csv.gz")
    count = int(title.split()[0])
    require(title == f"{count} Verified PRP test results", "wrong section")
    words = {}
    for r in csv.DictReader(rows[:count+1]):
        p = int(r["Exponent"])
        if p in target:
            word = r["Residue"]
            require(p not in words and len(word) == 16 and int(word,16) != 1
                    and r["ResidueType"] == "1" and r["ResidueBase"] == "3",
                    "ambiguous or unsuitable residue")
            words[p] = word
    require(len(target) == 23 and words.keys() == target.keys(), "missing PRP")
    original = read(CF/"p1-records/audit.json")["primenet"]["targets"]
    require(sorted(p for p in target if target[p] == 76) == original, "different TF76 group")
    return [(p,target[p],words[p]) for p in sorted(target)]


def stage_one(p, smooth, b2):
    e = 2*p*smooth
    # The power 3^h for the largest prefix h before the first modular
    # reduction can be seeded directly by the existing GMP prefix method.
    bits = e.bit_length()
    head_bits = 27
    while (e >> (bits-head_bits-1))*log2(3) < p-1:
        head_bits += 1
    left = bits-head_bits
    h = e >> left
    require(h*log2(3) < p-1 and (e >> (left-1))*log2(3) > p, "ambiguous reduction")
    require((p-1-(e*b2+1).bit_length())*log10(2) > 99_999_999, "cofactor size")
    # Check the suffix orientation by recovering the exact integer.
    suffix = format(e-(h<<left),f"0{left}b")
    require(int(format(h,"b")+suffix,2) == e, "bit order")
    return dict(prefix=h, seed_low64=f"{pow(3,h,1<<64):016X}", suffix_length=left,
                suffix_sha256=sha256(suffix.encode()).hexdigest())


def rank():
    trial = read(CF.parent/"broad-screen/cuda/summary.json")
    samples = [entry for entry in trial["trials"] if entry["plan"] == trial["fastest"]]
    square = fmean(r["checked_ms"] for r in samples)/1000
    limit = min(r["max_exp"] for r in samples)
    candidates = parents(limit)
    costs = read(CF/"yields.json")
    product = square*costs["product_seconds"]/costs["square_seconds"]
    gcd = costs["gcd_seconds"]
    raw = datadir/"pm1prob.c"
    require(ledger.digest(raw) == read(datadir/"effort-ranking.json")["pm1_source_sha256"],
            "smoothness table changed")
    survival = pm1_model(raw)
    group = []
    for spec in read(CF/"p1-pairs/plans.json")["ranges"]:
        b1, b2 = spec["b1"], spec["b2"]
        smooth = lcm_to(sieve(b1),b1)
        require(smooth == lcm(*range(1,b1+1)), "first-stage exponent")
        plan = spec["plans"]["48"]
        second = plan["setup_squares"]*square+(plan["total_operations"]-plan["setup_squares"])*product
        rows = []
        for p,bits,word in candidates:
            seed = stage_one(p,smooth,b2)
            prob = 1-survival(p,bits,b1,b2)
            score = prob*exp(GAMMA)*bits/p
            seconds = seed["suffix_length"]*square+second
            rows.append(dict(p=p,tf=bits,word=word,seed=seed,seconds=seconds,
                             factor_probability=prob,prime_proxy=score,serial_rate=score/(seconds+gcd)))
        rows.sort(key=lambda r:-r["serial_rate"])
        subset = [r for r in rows if r["tf"] == 76]
        original, = [r for r in costs["rows"] if (r["b1"],r["b2"]) == (b1,b2)]
        require(isclose(sum(r["factor_probability"] for r in subset),original["expected"]),
                "historical factor model changed")
        def results(pool):
            raw = fsum(r["seconds"] for r in pool)
            serial = raw + len(pool)*gcd
            # Overlap: one GCD processor running in parallel with the GPU.
            available = finish = 0
            for r in pool:
                available += r["seconds"]
                finish = max(finish,available)+gcd
            return dict(parents=len(pool),estimate_any_factor=1-prod(1-r["factor_probability"] for r in pool),
                        expected_screens=fsum(r["factor_probability"] for r in pool),
                        expected_prime_proxy=fsum(r["prime_proxy"] for r in pool),
                        gpu_seconds=raw,serial_seconds=serial,overlap_seconds=finish)
        group.append(dict(b1=b1,b2=b2,tf76=results(subset),all=results(rows),jobs=rows))
    return dict(plan=trial["fastest"],max_p=limit,square_seconds=square,product_seconds=product,
                gcd_seconds=gcd,schedules=group)


def compare():
    result = rank()
    pilot = read(HERE/"seed.json")
    top = max(result["schedules"],key=lambda s:s["jobs"][0]["serial_rate"])
    first = top["jobs"][0]
    require((pilot["p"],pilot["b1"],pilot["prp_word"]) == (first["p"],top["b1"],first["word"])
            and pilot["checks"][0]["low64"] == first["seed"]["seed_low64"]
            and pilot["exponent_bits"] == pilot["checks"][0]["bits"]+first["seed"]["suffix_length"],
            "different P-1 job")
    result["seed_sha256"] = ledger.digest(HERE/"seed.json")
    audit = read(HERE/"audit.json")
    require(ledger.digest(HERE/"result.json") == audit["result_sha256"]
            and audit["upper"] == 1<<75 and not audit["hits"] and audit["report_status"] == "verified",
            "check trial outcome first")
    timings = audit["timing"]["current"]["modes"]
    require([len(row["times"]) for row in timings] == [4,4,4], "invalid timing sample")
    times = [r["times"] for r in timings]
    t = [median(row) for row in times]
    best = audit["selected"]["mode"]
    totals = audit["totals"]
    counts = ledger._ledger()["totals"]
    require((totals["blocks"],totals["positions"],totals["exceptions"]) ==
            (counts["blocks"],counts["positions"],counts["exception_count"]),
            "combined counts differ")
    forecast = read(HERE.parent/"b73/marginal.json")["rows"]
    last, following = forecast[2:4]
    require(last["positions"] == totals["positions"] and following["low_bit"] == 75,
            "trial interval differs")
    seconds = totals["wall"]*following["positions"]/totals["positions"]
    rate = following["modeled_factor_probability"]/seconds
    joint_rate = rate/following["illustrative_cofactor_one_in"]
    for s in result["schedules"]:
        for name in ("tf76","all"):
            metrics = s[name]
            work = metrics["serial_seconds"]
            metrics["screens_vs_trial_rate_serial"] = metrics["expected_screens"]/(work*rate)
            metrics["prime_vs_trial_rate_serial"] = metrics["expected_prime_proxy"]/(work*joint_rate)
    result["trial"] = dict(median_seconds=t, median_speedup=t[0]/t[best],
                           median_fraction_saved=1-t[best]/t[0],
                           speedup_without_first_pair=sum(times[0][1:])/sum(times[best][1:]),
                           measured_wall=totals["wall"], prior_forecast=read(HERE.parent/"b74/next_cost.json")["seconds_if_rate_holds"],
                           next_seconds=seconds, next_factor_probability=following["modeled_factor_probability"],
                           next_hours_per_expected_screen=1/rate/3600)
    return result


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]), "usage: opportunities.py [--record]")
    result = compare()
    path = HERE/"opportunities.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(result,output,indent=2,allow_nan=False)
            output.write("\n")
    require(result == read(path),"replay differs")
    print(result["trial"])
    for s in result["schedules"]:
        print(s["b1"],s["b2"],s["jobs"][0]["p"],s["tf76"],s["all"])
