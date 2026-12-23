"""Calibrate first-hit recovery on the complete unsieved 2j+1 progression."""
from collections import Counter
from hashlib import sha256
import json
from math import prod
import sys

from measure import HERE, bins, check, factor_rows


def grouped_first(records, group):
    first = {}
    earliest = None
    no_hit = [1.]*4
    first_prime = [0.]*4
    empty = 1.
    model_first = 0.
    for j, (label, (prime, _, extra)) in enumerate(zip(records, group, strict=True)):
        # Changing the starting index of a group just permutes the four classes.
        i = j % 4
        if label:
            first.setdefault(i, label)
            if earliest is None:
                earliest = label
        model_first += empty*prime
        first_prime[i] += no_hit[i]*prime
        no_hit[i] *= 1-prime-extra
        empty *= 1-prime-extra
    return Counter(groups=1, occupied=1 in records, first_real=earliest==1,
                   recovered=1 in first.values(), returned=len(first),
                   returned_real=sum(x==1 for x in first.values()),
                   predicted_first=model_first,
                   predicted_recovered=1-prod(1-prob for prob in first_prime))


def calculate():
    data = json.loads((HERE/"result.json").read_bytes())
    source = HERE/"factor.cpp"
    check(sha256(source.read_bytes()).hexdigest()==data["source_sha256"], "changed controls")
    all_flags = factor_rows()
    reference = data["2"]
    start = 0
    rows = []
    total = Counter()
    for row in reference["rows"]:
        flags = all_flags[start:start+row["n"]]
        check(sha256(flags).hexdigest()==row["sha256"],"different labels")
        start += row["n"]
        offset = 0
        counts = Counter()
        for group in bins(row["m"], 2, len(flags), reference["full"]["prime_mean"]):
            counts.update(grouped_first(flags[offset:offset+len(group)],group))
            offset += len(group)
        check(len(flags)-offset==row["dropped"] and counts["groups"]==row["groups"]
              and counts["occupied"]==row["occupied"],"group mismatch")
        check(counts["first_real"]<=counts["recovered"]<=counts["occupied"],"bounds")
        total.update(counts)
        rows.append(dict(m=row["m"], **counts))
    return dict(totals=total, rows=rows)


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no option")
    result = calculate()
    output = HERE/"first.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(result,stream,indent=2)
            stream.write("\n")
    check(json.loads(output.read_bytes())==result,"different results")
    print(result["totals"])
