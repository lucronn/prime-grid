"""Check the simultaneous Proth criterion, projection and exact hit isolation."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
import sys

from pool import A, COUNT, HERE, M, MASK, REPORT, check


def prime(n):
    return n > 1 and all(n%p for p in range(2,isqrt(n)+1))


def project(residue, m, a):
    """Sum of hit multipliers from the GCD's residue modulo a²."""
    value, remainder = divmod(residue-1, a)
    check(remainder == 0, "invalid residue")
    return value * pow(2,-m,a) % a


def experiment(m, a, us):
    check(m%2 == 0 and a%6 == 1 and sum(us)<a and all(t%6==1 for t in us), "bad projection")
    check(max(us)*a < 1<<m, "outside Proth range")
    ns = {u: 1+(a*u << m) for u in us}
    truth = [u for u in us if prime(ns[u])]
    exponent = a*lcm(*us) << (m-1)
    calls = 0

    def query(subset):
        nonlocal calls
        calls += 1
        product = prod(ns[u] for u in subset)
        value = gcd(product, pow(3,exponent,product)+1)
        expected = [u for u in subset if u in truth]
        check(value == prod(ns[u] for u in expected), "wrong extracted product")
        hits = project(value % (a*a), m, a)
        check(hits == sum(expected), "wrong projected sum")
        return hits

    pool = us
    found = query(pool)
    if found:
        while len(pool)>1:
            mid = len(pool)//2
            left = query(pool[:mid])
            if left:
                pool, found = pool[:mid], left
            else:
                pool, found = pool[mid:], found-left
        check(found == pool[0] == truth[0], "wrong isolated hit")
    check(calls <= 1+(len(us)-1).bit_length(), "excessive queries")
    # Disprove the tempting swap of reduction with GCD.
    p = prod(ns.values())
    reduced = gcd(p%(a*a), (pow(3,exponent,a*a)+1)%(a*a))
    target = prod(ns[u] for u in truth) % (a*a)
    return len(truth), calls, None if reduced == target else dict(m=m,a=a,us=us,
            primes=[ns[u] for u in truth], reduced_first=reduced, correct=target)


def projection_checks():
    summary = json.loads(REPORT.read_bytes())
    raw = MASK.read_bytes()[COUNT//8:]
    check(sha256(raw).hexdigest()==summary["native"]["kept_sha256"], "different mask")
    mod = A*A
    base = A*pow(2,M,mod)%mod
    # Give every survivor a synthetic hit. This uses the real full-size
    # parameters but does not assert that any of them is a prime.
    value = 1
    singles = 0
    table = [[i for i in range(8) if byte>>i & 1] for byte in range(256)]
    for block, byte in enumerate(raw):
        for offset in table[byte]:
            u = 6*(8*block+offset)+1
            r = (1+u*base)%mod
            value = value*r%mod
            if singles < 200 or singles%4096 == 0:
                check(project(r,M,A)==u, "single hit")
            singles += 1
    check(singles==summary["native"]["kept"] and
          project(value,M,A)==summary["native"]["sum"], "full set decoding")
    return dict(synthetic_all=singles, projected=value, sum=project(value,M,A),
                max_calls=1+(singles-1).bit_length())


def controls():
    counts = Counter()
    trials = calls = hits = failures = 0
    first = None
    for a, size, start, stop in [(25,3,10,26),(625,14,16,24)]:
        us = [6*j+1 for j in range(size)]
        for m in range(start,stop+1,2):
            for group in (us, us[::2], us[1::2]):
                found, queries, counter = experiment(m,a,group)
                trials += len(group)
                calls += queries
                hits += found
                counts[str(found)] += 1
                if counter:
                    failures += 1
                    if first is None and found:
                        first = counter
    check("0" in counts and "1" in counts and any(int(k)>1 for k in counts), "no hit diversity")
    return dict(batches=sum(counts.values()), memberships=trials, prime_memberships=hits,
                by_prime_count=dict(counts), gcds=calls, reduction_swap_errors=failures,
                counterexample=first)


if __name__ == "__main__":
    check(sys.argv[1:] in ([],["--record"]),"use --record or no option")
    report = dict(controls=controls(), projection=projection_checks())
    print(report)
    name = HERE/"identity.json"
    if sys.argv[1:]:
        with name.open("x") as f:
            json.dump(report,f,indent=2)
            f.write("\n")
    check(json.loads(name.read_bytes())==report, "changed results")
