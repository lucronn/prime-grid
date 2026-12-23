"""Compare exact hits with the model and replay the two-prime decoder on the same groups."""
from collections import Counter
from math import exp, expm1, fsum, log1p, log2, sqrt
import json
from pathlib import Path
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory

from calibrate import HERE, count, positions, load_masks, digest
from pool import A, REPORT, check, common, primes
from syndrome import decode, pack, MASK, irreducible


def independent(w, shift, row, bits, kept, proved):
    # Recheck two small- and two matched-cut rows using Python arithmetic.
    # Reconstruct the complete sieve independently for the small cutoff.
    m, phase = row["m"], row["phase"]
    if shift == 0:
        h = common(1 << ((20*w)//27))
        mask = bytearray(len(bits))
        for j in range(1<<w):
            if h%(A*(6*j+1)) == 0:
                mask[j//8] |= 1 << (j%8)
        check(mask == bits, "eligible control")
        for p in primes(1<<w):
            if p <= 5:
                continue
            c = A*pow(2,m,p)%p
            root = (-1-c)*pow(6*c,-1,p)%p
            for j in range(root,1<<w,p):
                mask[j//8] &= ~(1 << (j%8))
        check(mask == kept, "trial control")
    total = 0
    for i in positions(kept):
        n = 1+(A*(6*(phase+(i<<shift))+1) << m)
        check((pow(3,(n-1)//2,n)==n-1) == bool(proved[i//8]>>(i%8)&1), "independent Proth")
        total += 1
    return total


def recover(group, m, counts):
    # The exact Proth labels supply the bits for this calibration.
    # Compute the field label from N itself, independently of the inverse map.
    word = 0
    truth = []
    p0,p1,p2 = 1.,0.,0.
    for j,prob,is_prime in group:
        p0,p1,p2 = p0*(1-prob), p1*(1-prob)+p0*prob, p2*(1-prob)+p1*prob
        if is_prime:
            truth.append(j)
            n = ((6*j+1)*A << m)+1
            word ^= pack(((n-1)>>(m+1))&MASK)
    decoded = decode(word)
    if len(truth) <= 2:
        check(decoded == truth, "wrong recovered prime indices")
    elif len(truth) == 3:
        check(decoded is None, "triple should be detected")
    counts["predicted_one_or_two"] += p1+p2
    counts["groups"] += 1
    counts["empty"] += not truth
    counts["one"] += len(truth)==1
    counts["two"] += len(truth)==2
    counts["three_or_more"] += len(truth)>2
    counts["overload_rejected"] += decoded is None
    counts["overload_aliased"] += len(truth)>2 and decoded is not None


def chunks(w, shift, row, kept, proved, target, counts):
    # Pick the endpoint nearest target cumulative hazard before observing
    # the results. Drop the final incomplete chunk of each exponent.
    hazard = 0.
    group = []
    outcomes = []
    for i in positions(kept):
        j = row["phase"]+(i<<shift)
        prob = exp(0.5772156649015329)*w/(row["m"]+log2(A*(6*j+1)))
        step = -log1p(-prob)
        if hazard+step/2 >= target:
            recover(group, row["m"], counts)
            outcomes.append((-expm1(-hazard), int(any(hit for _,_,hit in group))))
            hazard = 0.
            group = []
        hazard += step
        group.append((j,prob,bool(proved[i//8] >> (i%8) & 1)))
    return dict(m=row["m"], groups=len(outcomes), hits=sum(x for p,x in outcomes),
                expected=fsum(p for p,x in outcomes), dropped=len(group))


def study(exe, source, target, counts):
    w = source["width"]
    shift = source["stride"].bit_length()-1
    rows = source["rows"]
    cases = [(row["m"],row["phase"]) for row in rows]
    eligible, _ = load_masks(w)
    totals = []
    checked = 0
    for row, masks in zip(rows, count(exe,w,shift,cases,eligible), strict=True):
        bits, kept, proved = masks
        check(digest(kept+proved) == row["mask_hash"], "sample drift")
        if row["m"] in (100,346):
            checked += independent(w,shift,row,bits,kept,proved)
        totals.append(chunks(w,shift,row,kept,proved,target,counts))
    groups = sum(row["groups"] for row in totals)
    observed = sum(row["hits"] for row in totals)
    expected = fsum(row["expected"] for row in totals)
    check(counts["groups"]==groups and groups-counts["empty"]==observed, "group totals")
    counts["observed_fraction"] = (counts["one"]+counts["two"])/groups
    counts["predicted_fraction"] = counts["predicted_one_or_two"]/groups
    delta = (observed-expected)/groups
    deviations = [row["hits"]-row["expected"]-delta*row["groups"] for row in totals]
    check(len(deviations)==40, "cluster count changed")
    halfwidth = 2.022691*statistics.stdev(deviations)*sqrt(len(deviations))/groups
    result = dict(groups=groups, hits=observed, expected=expected, observed_fraction=observed/groups,
                  predicted_fraction=expected/groups, difference=delta,
                  row_cluster_difference_95=[delta-halfwidth,delta+halfwidth],
                  dropped=sum(row["dropped"] for row in totals), direct_python_checks=checked)
    print(w,result,flush=True)
    return dict(summary=result,rows=totals)


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"],["--recovery"]), "expected --record, --recovery or no option")
    irreducible()
    recovery = dict(small=Counter(),matched_cuts=Counter())
    calibration = json.loads((HERE/"calibration.json").read_bytes())
    probability = json.loads(REPORT.read_bytes())["design"]["model"]["any_prime"]
    target = -log1p(-probability)
    source = HERE/"count.cpp"
    check(calibration["source"] == digest(source.read_bytes()),"count source changed")
    with TemporaryDirectory(dir=HERE) as tmp:
        exe = Path(tmp)/"count"
        subprocess.run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-isystem",
                        "/opt/homebrew/include", str(source), "-L/opt/homebrew/lib", "-lgmpxx",
                        "-lgmp", "-o", str(exe)], check=True)
        report = dict(target=probability)
        for name, counts in recovery.items():
            report[name] = study(exe,calibration[name],target,counts)
    file = HERE/"occupancy.json"
    if sys.argv[1:] == ["--record"]:
        with file.open("x") as f:
            json.dump(report, f, indent=2)
            f.write("\n")
    check(json.loads(file.read_bytes())==report,"different occupancy results")
    output = HERE/"recovery.json"
    print(json.dumps(recovery))
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(recovery,f,indent=2)
            f.write("\n")
    check(json.loads(output.read_bytes())==recovery, "changed recovery counts")
