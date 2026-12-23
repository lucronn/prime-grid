"""Check how much of either neighbor of a Mersenne cofactor we can factor cheaply."""
from math import isqrt,prod
import csv
import json
from pathlib import Path

here = Path(__file__).resolve().parent
records = json.loads((here/"summary.json").read_bytes())
primes = [q for q in range(2,10001) if all(q%r for r in range(2,isqrt(q)+1))]


def valuation(p,f,offset,q):
    # C+offset is divisible by q^a iff f(C+offset) is divisible by f*q^a.
    a = 0
    modulus = f*q
    while (pow(2,p,modulus)-1+offset*f)%modulus==0:
        a += 1
        modulus *= q
    return a


def analyze(p):
    with (here/f"M{p}.csv").open() as stream:
        f = prod({int(row["Factor"]) for row in csv.DictReader(stream)})
    assert pow(2,p,f)==1 and f>1 and all(p%i for i in range(2,isqrt(p)+1))
    row = dict(p=p,divisor=str(f),cofactor_bits=p+1-f.bit_length())
    for offset,key in [(-1,"minus"),(1,"plus")]:
        parts = {}
        for q in primes+[p]:
            a = valuation(p,f,offset,q)
            if a:
                parts[q] = a
        # f(C ± 1) = 2^p - (1 ∓ f). f is odd.
        d = abs(1-offset*f)
        assert parts[2]==(d & -d).bit_length()-1
        if offset==-1:
            assert p in parts
        size = prod(q**a for q,a in parts.items())
        assert (pow(2,p,f*size)-1+offset*f)%(f*size)==0
        row[key]=dict(prime_powers=parts,bits=size.bit_length())
    return row


if __name__=="__main__":
    ll=records["lucas_lehmer"]
    screened = [analyze(r["p"]) for r in records["results"]+ll["results"]]
    unresolved = [analyze(r["p"]) for r in ll["outside_method"]]
    assert len(set(r["p"] for r in screened+unresolved))==50
    print(json.dumps(dict(screened=screened,remaining=unresolved),indent=2))
