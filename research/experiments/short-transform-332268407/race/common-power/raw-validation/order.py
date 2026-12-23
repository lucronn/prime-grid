"""Isolate the effect of group order and optimize the model interval length."""
import json
from math import comb, exp, log, sqrt
from pathlib import Path
import sys
from measure import EXPONENT, WIDTH, check, scale, square_sum

HERE = Path(__file__).resolve().parent


def sizes(m,c,n,target):
    # Recount boundaries from the log weights alone.
    start=0
    mass=0.
    for j in range(n):
        p=scale(c)/log(1+((c*j+1)<<m))
        if mass+p/2 >= target:
            yield j-start
            mass=0.
            start=j
        mass += p


def permutation(c,result):
    # Conditional expectation under a uniform permutation of each entire
    # row's three classes. A fixed k-set is a sample without replacement.
    assigned=groups=0
    usable=occupied=0.
    for row in result["rows"]:
        n,a,b=row["n"],row["primes"],row["false"]
        z=n-a-b
        lengths=list(sizes(row["m"],c,n,result["full"]["prime_mean"]))
        check(len(lengths)==row["groups"] and sum(lengths)==n-row["dropped"],
              "different group lengths")
        for k in lengths:
            denom=comb(n,k)
            occupied += 1-comb(n-a,k)/denom
            one = a*comb(z,k-1)
            two = (comb(a,2)+a*b)*comb(z,k-2)
            usable += (one+two)/denom
            groups += 1
            assigned += k
    check(assigned+result["totals"]["dropped"]==result["totals"]["n"],"bad totals")
    return dict(groups=groups,observed_usable=result["totals"]["decodable_fraction"],
                shuffled_usable=usable/groups,observed_occupied=result["totals"]["occupied_fraction"],
                shuffled_occupied=occupied/groups)


def optimize(c):
    # Model f(x)=exp(-s*x)*(x+b*x*x) for mean x real primes.
    # Stationary point comes from 1+(s-1)*x-s*b*x*x=0.
    s=square_sum(c)
    b=s-0.5
    x=(s-1+sqrt((s-1)**2+4*s*b))/(2*s*b)

    def probability(rate):
        return exp(-s*rate)*(rate+b*rate*rate)

    def evaluate(n):
        rate=scale(c)*n/(EXPONENT*log(2)+log(c*n)-1)
        return dict(count=n,prime_mean=rate,poisson_success=probability(rate))

    k=1<<WIDTH
    # The decoder supports only 2^27 distinct labels.
    return dict(unconstrained_mean=x,unconstrained_success=probability(x),
                whole=evaluate(k),three_quarters=evaluate(3*k//4))


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]),"use --record or no option")
    data=json.loads((HERE/"result.json").read_bytes())
    report={}
    for c in (2,6):
        report[str(c)]=dict(order=permutation(c,data[str(c)]),interval=optimize(c))
    path=HERE/"order.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(report,out,indent=2)
            out.write("\n")
    check(report==json.loads(path.read_bytes()),"different order result")
    print(report)
