"""Proof schedules for all surviving packed inputs after the 51-bit screen."""
from math import exp, log2, prod
import json
import sys

from criteria import HERE, M, Q, axes, bound, check, schedule

RACE = HERE.parent
sys.path.insert(0,str(RACE/"quartets/proof-prefix"))
from proof_prefix import Interval, ceildiv, power


def leading(row):
    # A unit in the last retained place of B^(4m) is larger than B^(3m).
    # This bounds the correction to the numerator by one unit.
    b,d = row["B"],row["odd_part"]
    high = power(b,4*M)
    check(power(b,3*M).bits()<high.shift, "insufficient correction bound")
    numerator = Interval(high.lo-1,high.hi,high.shift)
    exponent = Interval(numerator.lo//(2*d),ceildiv(numerator.hi,2*d),high.shift)
    check(exponent.bits()==row["main_squares"]+1,"exponent size")
    head = exponent.head(1024)
    for step in range(23,31):
        value = head >> (1023-step)
        raw = power(row["witness"],value)
        if raw.bits()>numerator.bits():
            before = power(row["witness"],value>>1)
            check(before.bits()<numerator.bits(),"ambiguous first reduction")
            return dict(head_1024=f"{head:0256x}",first_reduction=step,raw_bits=raw.bits(),
                        before_bits=before.bits(),prefix=value,modulus_bits=numerator.bits())
    raise ValueError("first reduction outside range")


def costs(row):
    # Use the same rough-number estimate on both families. The Mersenne
    # reference includes its previously completed P-1 adjustment.
    reference = json.loads((RACE/"broad-screen/refresh-8m/result.json").read_bytes())
    baseline = reference["models"]["mertens"]["reference"]
    device = reference["t4_reference"]
    check(baseline["p"]==device["p"]==337223773, "wrong T4 reference")
    reference_ms = device["checked_ms"]*device["p"]
    b = row["B"]
    one_in = (4*M*log2(b))/(51*exp(0.5772156649015329))
    target = reference_ms*baseline["one_in"]/one_in
    return dict(rough_one_in=one_in,target_days=target/86400000,
                target_ms_per_square=target/row["main_squares"],
                reference_rough_one_in=baseline["one_in"],reference_ms=reference_ms)


def evaluate():
    values = axes()
    source = json.loads((HERE/"deeper.json").read_bytes())["result"]
    current = source["deeper"]
    packed = json.loads((HERE/"criteria.json").read_bytes())["packed_survivors"]
    check(source["control"]["remaining"]==packed and current["hi"]==51,"wrong depth")
    excluded = {f["rank"] for f in current["factors"]}
    check([i for i in packed if i not in excluded]==current["remaining"],"lost rank")
    rows = []
    for rank in current["remaining"]:
        row = schedule(values,10,rank)
        b = row["B"]
        check(2*bound(b,M)<Q and 4*M*row["witness"]<b,"coefficient limit")
        check(prod(row["primes"])==row["odd_part"],"radical mismatch")
        row.update(leading(row))
        rows.append(row)
    masks = [r["rank"] for r in rows if "obstruction_sieve" in r]
    return dict(covered=len(rows),by_size=len(rows)-len(masks),by_indices=masks,
                leading_cost=costs(rows[0]),schedules=rows)


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]), "usage: plans.py [--record]")
    result = evaluate()
    output = HERE/"plans.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    check(json.loads(output.read_bytes())==result, "plan replay mismatch")
    print({k:v for k,v in result.items() if k!="schedules"})
    print(result["schedules"][0])
