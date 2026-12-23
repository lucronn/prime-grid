"""What another bit of P-1 complement screening buys at the measured 73-bit rate."""
from hashlib import sha256
from math import exp, expm1, fsum, log, log2
import json
from pathlib import Path
import sys

import counts
import build
from build import here, m, require
sys.path.insert(0,str(m.project))
from rank_public_effort import GAMMA, pm1_model

def evaluate():
    actual=json.loads((here/"audit.json").read_bytes())
    require(actual["upper"]==1<<73 and not actual["hits"],"unverified 73-bit result")
    data=here.parents[4]/"prime-candidate-shortcut/20261215"
    pm1=data/"pm1prob.c"
    require(sha256(pm1.read_bytes()).hexdigest()==json.loads(
        (data/"effort-ranking.json").read_bytes())["pm1_source_sha256"],"changed P-1 model")
    p,b1,b2=counts.P,counts.B1,counts.B2
    survival=pm1_model(pm1)
    # Valid wheel residues depend on m mod 4620 only.
    residues=counts.residues
    counts.residues=lambda mult: residues(mult%counts.WHEEL)
    # Throughput extrapolation holds the measured number of positions per second
    # constant. Larger strike tables and additional host transfers can reduce it.
    speed=actual["totals"]["positions"]/actual["totals"]["wall"]
    rates=[]
    out=[]
    for bits in range(72,77):
        first,last=m.controls.interval(1<<bits,1<<(bits+1))
        require(last<b1*b1 and first>b2,"outside single large prime regime")
        _,positions,max_m=counts.paired(first,last)
        if bits==72:
            require(positions==actual["totals"]["positions"],"position count changed")
        samples=8192
        centers=[bits+(i+.5)/samples for i in range(samples)]
        rate=fsum(log((u-log2(2*p))/log2(b2))/u for u in centers)/samples
        s0=survival(p,bits,b1,b2)
        s1=survival(p,bits+1,b1,b2)
        alt=log((bits+1)/bits)+log(s0/s1)
        require(abs(rate-alt)<.00005,"independent smoothness estimate differs")
        prob=-expm1(-rate)
        # Sensitivity only. After a factor at the midpoint, treat the cofactor
        # like a random integer of this size pre-screened through this depth.
        # This ignores dependencies between the factor and its complement.
        u=bits+.5
        one_in=(p-u)*exp(-GAMMA)*survival(p,u,b1,b2)/u
        if bits>72: rates.append(rate)
        seconds=positions/speed
        out.append(dict(low_bit=bits,high_bit=bits+1,positions=positions,max_m=max_m,
            modeled_factor_probability=prob, quarter_bit_check=-expm1(-alt),
            seconds_at_observed_rate=seconds, factors_per_hour_proxy=3600*prob/seconds,
            illustrative_cofactor_one_in=one_in, joint_probability_proxy=prob/one_in))
    return dict(prior=sha256((here/"audit.json").read_bytes()).hexdigest(),
                positions_per_second=speed,rows=out,probability_next_four_bands=-expm1(-fsum(rates)),
                next_four_seconds=sum(r["seconds_at_observed_rate"] for r in out[1:]))

if __name__=="__main__":
    value=evaluate()
    if sys.argv[1:]==["--record"]:
        with (here/"marginal.json").open("x") as f: json.dump(value,f,indent=2)
    require(value==json.loads((here/"marginal.json").read_bytes()),"different model result")
    print(json.dumps(value,indent=2))
