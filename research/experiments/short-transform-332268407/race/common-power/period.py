"""Check the two input-period claims by explicit CRT witnesses on small batches."""
import json
from math import gcd, lcm, prod
import sys

from identity import prime
from pool import HERE, check


def endpoint_control(ns):
    """All members are coprime, so the common residue period is their product."""
    p = prod(ns)
    for n in ns:
        factor = p//n
        check(gcd(n, factor) == 1, "expected presieved batch")
        z = -factor * pow(factor, -1, n) % p
        check((z+1)%n == 0, "missed hit")
        check(all((z+factor+1)%v for v in ns), "unwanted OR hit")


def base_control(a, m, us):
    ns = [1+((a*u)<<m) for u in us]
    p = prod(ns)
    e = (a*lcm(*us)) << (m-1)
    primes = [n for n in ns if prime(n)]
    g = prod(primes)
    check(gcd(p, pow(3,e,p)+1) == g, "wrong prime product")
    def projected(z):
        return gcd(p, pow(z,e,p)+1) % (a*a)
    # Only the prime members can contribute, and the sign is Euler's.
    for z in range(32):
        expected = prod(n for n in primes if pow(z,(n-1)//2,n) == n-1)
        check(projected(z)==projected(z+g)==expected%(a*a), "period mismatch")
    for q in primes:
        # If G/q were a period, then every multiple would also be a period.
        # Choose such a multiple which is 3 (mod q), 0 on the other primes.
        shift = (g//q) * (3*pow(g//q, -1, q)%q)
        check(projected(shift)==q%(a*a) and projected(shift)!=projected(0), "smaller period")
    return len(primes)


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]), "use --record or no options")
    counts = dict(groups=0, endpoint_witnesses=0, prime_witnesses=0, base_checks=0)
    for a, size, start, stop in [(25,3,10,26),(625,14,16,24)]:
        for m in range(start,stop+1,2):
            us = [6*i+1 for i in range(size)]
            ns = [1+((a*u)<<m) for u in us]
            clean = [n for n in ns if all(n%d for d in range(2,size+1))]
            endpoint_control(clean)
            counts["endpoint_witnesses"] += len(clean)
            counts["prime_witnesses"] += base_control(a,m,us)
            counts["groups"] += 1
            counts["base_checks"] += 32
    print(counts)
    output = HERE/"period.json"
    if sys.argv[1:]:
        with output.open("x") as f:
            json.dump(counts,f,indent=2)
            f.write("\n")
    check(counts==json.loads(output.read_bytes()), "changed checks")
