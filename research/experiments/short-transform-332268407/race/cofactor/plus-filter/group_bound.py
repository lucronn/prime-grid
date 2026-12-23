"""Combine favorable free q-1 coverage with the continuous curve model.

Grant every factor q below 2^128. Above that, grant every factor for
which k=(q-1)/stride is fully smooth through 2^b, with no restrictions
on prime powers, quantity of large primes or cost. In the rough-number
model this adds hazard int_128^infty rho((x-log2(stride))/b) dx/x.
Round the stride upward. This overcovers all ordinary q-1 divisibility
schedules whose extra primes are <=2^b, including repeated extensions.

If r>2^b divides k then r divides q-1. An exponent using the fixed stride
and primes up to 2^b misses at least one copy of r. A uniform element of
the cyclic group has probability <=1/r of falling into the annihilated
subgroup. All such exponents on one base are nested inside the subgroup
of index r. Allow a new random base per square for a full-test budget.
Bound the residual risk by the union bound under this random-base model.
The model does not bound intentionally structured bases.

For q+1 and ECM use the high-factor ceiling in limits.py. They can only
filter independently marked factors left by the free operations. Prior
P-1 work is ignored in the ceiling so it can overestimate new coverage.
"""
from math import exp, log
from pathlib import Path
import json
import sys

from limits import Z, GRID, SCALE, upper_rho, upper_rate

HERE=Path(__file__).resolve().parent

def smooth_hazard(credit,b):
    # Substitute u=(x-credit)/b. The integrand in u is decreasing.
    # For u>=8 use the same Dickman integral bound as limits.py.
    table=upper_rho()
    first=(Z-credit)*GRID//b
    end=8*GRID
    assert GRID<first<end and first*b//GRID+credit<=Z
    body=sum((table[i]/SCALE)*b/(b*i+GRID*credit) for i in range(first,end))
    tail=table[end]/SCALE*(1+1/8)*b/(8*b+credit)
    return body+tail

def scenario(data):
    steps=data["steps"]
    assert steps < 2**29 and data["stride"]<2**40
    # Use 2^29 as an upper bound on log_2 N and on the number of
    # independently submitted bases.
    chance_qplus=upper_rate(steps)["ratio"]
    assert chance_qplus<1
    reported=log(Z/data["tf"])
    rows=[]
    credit=(data["stride"]-1).bit_length()
    for b in (40,48,56,64):
        smooth=smooth_hazard(credit,b)
        extra=(2**29/2**b)*log((2**29)/Z)
        hazard=reported+smooth+extra
        rows.append(dict(order_prime_bits=b,log_stride_ceiling=credit,
                         free_trial_hazard=reported,free_smooth_hazard=smooth,
                         random_base_hazard=extra,free_rejection=1-exp(-hazard),
                         speedup_vs_unfiltered=exp(hazard)))
    return dict(tf=data["tf"],high_curve_ratio=chance_qplus,rows=rows)

if __name__=="__main__":
    inputs=json.loads((HERE/"first.json").read_text())
    result={label:scenario(inputs[label]) for label in ("gfn","mersenne")}
    if sys.argv[1:]==["--record"]:
        with (HERE/"group_bound.json").open("x") as f:
            json.dump(result,f,indent=2)
    assert result==json.loads((HERE/"group_bound.json").read_bytes())
    for label,out in result.items():
        print(label,[(r["order_prime_bits"],round(r["free_rejection"],5),
                      round(r["speedup_vs_unfiltered"],5)) for r in out["rows"]])
