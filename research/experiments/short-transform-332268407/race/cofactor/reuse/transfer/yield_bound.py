"""Estimate a generous upper envelope for the extra prime-complement opportunities."""

from hashlib import sha256
import json
from math import exp2, log, log2
from pathlib import Path
import sys

from phase import rank


def best_cutoff(p, a, price):
    # Allow a continuously divisible product budget and every removed factor
    # from the first untested G. Grant two products for rounding and the seed.
    credit = p / (p-1-2*a)
    scale = price / (2*p*(p/log2(3)+1))
    def extra(b):
        return credit*log(b/a)
    def cost(b):
        return p-1-p.bit_length()-2*price + scale*(exp2(b)-exp2(a))
    def rate(b):
        return (1+extra(b))/cost(b)
    def slope(b):
        return credit/b*cost(b) - (1+extra(b))*scale*log(2)*exp2(b)
    low, high = float(a), float(2*a)
    assert slope(high) < 0
    if slope(low) > 0:
        for _ in range(45):
            mid = (low+high)/2
            if slope(mid) > 0:
                low = mid
            else:
                high = mid
    assert all(rate(low) >= rate(b)*(1-1e-13) for b in range(a, 2*a+1))
    return dict(p=p, tf=a, to_bits=low, gain_vs_same_parent=p*rate(low),
                extra_odds=extra(low), extra_cost=cost(low)/p-1)


def main():
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    sources = {}
    candidates, counts = rank.get_inputs(False, sources)
    old = json.loads((rank.HERE/"ranking.json").read_bytes())
    assert all(old["sources"][k] == r for k,r in sources.items()) and old["reports"] == counts
    model = rank.DATA/"pm1prob.c"
    prior = json.loads((rank.DATA/"effort-ranking.json").read_bytes())
    assert sha256(model.read_bytes()).hexdigest() == prior["pm1_source_sha256"]
    survive = rank.pm1_model(model)
    rates = {}
    for p,(a,b1,b2) in candidates.items():
        rates[p] = (a-1)/(rank.GAMMA*p*p*survive(p,a,b1,b2))
    leader = max(rates, key=rates.get)
    assert leader == old["leaders"][0]["p"]
    best = rates[leader]
    assert abs(1/(best*leader) - old["leaders"][0]["odds_denominator"]) < 1e-6
    groups = []
    for price in (1.0, 0.5):
        table = [best_cutoff(p, a, price) for p,(a,_,_) in candidates.items()]
        for row in table:
            row["vs_leader"] = row["gain_vs_same_parent"] * rates[row["p"]]/best
        active = [row for row in table if row["to_bits"] > row["tf"]]
        groups.append(dict(product_cost=price, active=len(active),
                           best_if_extending=max(active, key=lambda x:x["vs_leader"]),
                           most_relative_gain=max(table, key=lambda x:x["gain_vs_same_parent"]),
                           overall=max(table, key=lambda x:x["vs_leader"])))
    result = dict(parents=len(candidates), leader=leader, models=groups)
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(path.read_bytes())
    for row in groups:
        print(row["product_cost"], row["active"], row["best_if_extending"], row["overall"])


if __name__ == "__main__":
    main()
