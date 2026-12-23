"""Check the 15,000–180,000 PRPLL stage-two plan on the host."""
from collections import defaultdict, deque
from hashlib import sha256
import json
from math import gcd, isqrt, lcm
from pathlib import Path


B1, B2 = 15_000, 180_000
P = 340_120_457


def require(ok, message):
    if not ok:
        raise ValueError(message)


def orders():
    prime = bytearray([1]) * (B2+1)
    for q in range(2, isqrt(B2)+1):
        if prime[q]:
            prime[q*q::q] = bytes((B2-q*q)//q+1)
    result = [q for q in range(B1+1, B2+1) if prime[q]]
    require(len(result) == 14588, "unexpected prime count")
    return result


def expected(d, m, primes):
    # The default window spans at least 2^22, larger than this entire range.
    # Match two sorted queues for each pair of opposite classes modulo 2d.
    lanes = defaultdict(deque)
    for q in primes:
        lanes[q % (2*d)].append(q)
    jobs = set()
    pairs = 0
    for r in range(1, d):
        left = lanes.get(r, deque())
        right = lanes.get(2*d-r, deque())
        while left or right:
            if left and right and abs(left[0]-right[0]) < 2*m:
                a, b = left.popleft(), right.popleft()
                jobs.add(((a+b)//(2*d), abs(a-b)//2))
                pairs += 1
            else:
                q = left.popleft() if left and (not right or left[0] < right[0]) else right.popleft()
                k = (q+d//2)//d
                jobs.add((k, abs(q-k*d)))
    require(len(jobs)+pairs == len(primes), "duplicate or missing reference items")
    return jobs, pairs


def historical(d, jobs, smooth):
    # Use the historical parent exponent with its own factor. Accumulate
    # the actual difference product modulo each q, avoiding the large parent.
    data = json.loads((Path(__file__).resolve().parents[1]/"yields.json").read_bytes())
    require(P in data["targets"] and data["best"]["b1"] == B1 and data["best"]["b2"] == B2,
            "different bounds or target")
    centers = {k for k,n in jobs}
    offsets = {n for k,n in jobs}
    hits = []
    for witness in data["witnesses"]:
        p, q = witness["p"], int(witness["q"])
        e = 2*p*smooth
        order = (q-1)//gcd(q-1, e)
        require(q > 1 and pow(2,p,q) == 1 and order == witness["extra_prime"], "bad control")
        x = pow(3,e,q)
        require(pow(x,order,q) == 1, "incorrect control order")
        giant = {k:pow(x, (k*d)**2, q) for k in centers}
        baby = {n:pow(x, n*n, q) for n in offsets}
        acc = 1
        for k, n in jobs:
            acc = acc * (giant[k]-baby[n]) % q
        require(acc == 0, "historical factor missed")
        hits.append(p)
    require(len(hits) == len(set(hits)) == 7, "missing controls")
    return hits


def coverage(d, m, items):
    require(type(d) is int and d >= 4 and d % 2 == 0 and
            type(m) is int and m >= d//2, "invalid D or M")
    smooth = lcm(*range(1,B1+1))
    require(smooth % d == 0, "unsupported wheel")
    table = {n for n in range(1,m) if gcd(n,d) == 1}
    # Inclusion-exclusion on the 11-smooth wheels in pm1::stage2Ds().
    terms = [(1,1)]
    rest = d
    for q in (2,3,5,7,11):
        if rest % q == 0:
            terms += [(q*t,-sign) for t,sign in terms]
            while rest % q == 0:
                rest //= q
    require(rest == 1 and len(table) == sum(sign*((m-1)//t) for t,sign in terms),
            "unsupported stock wheel or table size")
    primes = orders()
    jobs = [(k,n) for k,n in items]
    require(len(set(jobs)) == len(jobs), "duplicate P-1 item")
    first, last = (B1+1+d//2)//d, (B2+d//2)//d
    target = set(primes)
    covered = set()
    for k,n in jobs:
        require(type(k) is int and type(n) is int and first <= k <= last and n in table,
                "item outside stage-two table")
        a = k*d
        endpoints = {a-n,a+n} & target
        require(endpoints and all((a*a-n*n)%q == 0 for q in endpoints), "useless difference")
        covered.update(endpoints)
    require(covered == target, "missing prime endpoint")
    reference, pairs = expected(d,m,primes)
    require(set(jobs) == reference, "pairing differs from the stock default window")
    hits = historical(d, jobs, smooth)
    return dict(d=d, m=m, table_size=len(table), primes=len(covered), differences=len(jobs),
                pairs=pairs, cross_pairs=sum(2*n>d for k,n in jobs),
                controls=len(hits), historical_hits=hits,
                schedule_sha256=sha256(json.dumps(jobs,separators=(",",":")).encode()).hexdigest())
