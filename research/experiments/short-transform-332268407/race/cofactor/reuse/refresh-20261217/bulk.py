"""Offline controls and model bounds for extracting divisors by preset power GCDs."""

import csv
from decimal import Decimal, localcontext
from itertools import combinations
import json
from math import ceil, gcd, isqrt, prod

from catalogue import ARCHIVE, HERE, catalogue, reports, require, snapshot
from model import Distribution, model


CAP = 1 << 33
SMALL = {
    11: [23, 89],
    23: [47, 178481],
    29: [233, 1103, 2089],
    37: [223, 616318177],
    41: [13367, 164511353],
}


def small_controls():
    comparisons = proper = multiple = 0
    for p, factors in SMALL.items():
        m = (1 << p)-1
        require(m == prod(factors) and all(all(q%d for d in range(2, isqrt(q)+1))
                                           for q in factors), "factorization failed")
        exponents = {1, 2, 3, 7, 11, 1 << (p//2), 1 << (p-1), m-1, 2*p, *factors}
        # Force a hit on two divisors at once as a positive control.
        exponents.add(1+(factors[0]-1)*(factors[1]-1))
        for a, b in combinations(sorted(exponents), 2):
            for sign in (-1, 1):
                g = gcd(m, pow(3, b, m)+sign*pow(3, a, m))
                hits = [q for q in factors if pow(3, b-a, q) == (-sign)%q]
                require(g == prod(hits) and all(pow(3, 2*(b-a), q) == 1 for q in hits),
                        "incorrect power collision")
                comparisons += 1
                proper += 1 < g < m
                multiple += 1 < g < m and len(hits) > 1
    require((comparisons, proper, multiple) == (684, 41, 2), "small controls changed")
    return {"signed_gcds": comparisons, "proper": proper, "multiple": multiple}


def divisor_controls():
    cases = 0
    for e in (8, 20, 29, 77, 210, 2310, 90090):
        divisors = [d for d in range(1, 2048) if e%d == 0]
        phi = {d: sum(gcd(a, d) == 1 for a in range(1, d+1)) for d in divisors}
        for k in range(1, 2048):
            require(sum(phi[d] for d in divisors if k%d == 0) == gcd(e, k), "totient sum")
            cases += 1
    return cases


def archive_controls():
    raw = reports(json.loads((HERE/"sparse.json").read_bytes()))
    parents = set(snapshot.lines(raw["all-prpcf.csv.gz"]))
    for kind in ("prp", "ll"):
        parents.update(snapshot.factor_status(raw[f"all-{kind}.csv.gz"]))

    pairs = set()
    for p in parents:
        for folder in (ARCHIVE, HERE.parent):
            path = folder/f"M{p}.csv"
            if path.is_file():
                for row in csv.DictReader(path.read_text().splitlines()):
                    require(p == int(row["Exponent"]), "wrong parent")
                    pairs.add((p, int(row["Factor"])))
    require(len(pairs) == 63 and {p for p, _ in pairs} == parents, "archive coverage")
    for row in csv.DictReader((HERE/"recent.csv").read_text().splitlines()):
        pairs.add((int(row["Exponent"]), int(row["Factor"])))
    require(len(pairs) == 409, "recent coverage")

    hits = []
    comparisons = 0
    for p, q in sorted(pairs):
        k, rem = divmod(q-1, 2*p)
        require(k > 0 and rem == 0 and pow(2, p, q) == pow(3, q-1, q) == 1,
                "divisibility or base period")
        # Compute on each known divisor directly. No full endpoint is needed here.
        x = pow(2, p, q-1)
        exponents = (0, 1, p, 2*p, pow(2, p//2, q-1), pow(2, p-1, q-1), x-2, x)
        for a, b in combinations(exponents, 2):
            e = 2*abs(a-b)
            require(gcd(e, q-1) <= 2*p*gcd(e, k), "group fraction")
            left, right = pow(3, a, q), pow(3, b, q)
            collision = left == right or left+right == q
            require(collision == (pow(3, e, q) == 1), "signed collision")
            if collision:
                hits.append((p, q))
            comparisons += 1
    require(hits == [(339589931, 679179863)]*7, "unexpected signed hit")
    return {"factor_records": len(pairs), "comparisons": comparisons,
            "collisions": len(hits), "only_pair": hits[0]}


def tail(bits, parents):
    """Rankin bound using natural logs and an elementary prime sum estimate."""
    with localcontext() as context:
        context.prec = 60
        two = Decimal(2)
        s = Decimal(3)/34
        log_x = 34*two.ln()
        small = 8*(1+(1+2*log_x).ln())
        large = Decimal(4)/34
        higher = 1/(2*(1-two**(s-1))*(1-2*s))
        log_product = small+large+higher
        require(log_product < Decimal("40.405584"), "Euler estimate")
        single = (1+1/(1-s))*log_product.exp()*two**(-s*(bits-32))
        return single, single*parents, single*parents*CAP**2


def replay():
    stats, depths, groups = catalogue()
    timing = json.loads((ARCHIVE.parent/"broad-screen/cuda/summary.json").read_bytes())
    seconds = min(test["checked_ms"] for test in timing["trials"])/1000
    steps = ceil(365.25*86400/seconds)
    require(2*max(depths) < 2**32 and max(depths)+steps+4 < CAP, "exponent budget")
    require(stats["parents"] == 3533, "archive count changed")

    dist = Distribution()
    forecasts = {}
    for bits in (1024, 2048):
        single, one, pairs = tail(bits, stats["parents"])
        odds = {}
        for name, group in groups.items():
            rows = sorted((p, depths[p]) for p in group)
            probability, _ = model(rows, dist.individual)
            odds[name] = probability(bits)
        forecasts[bits] = {"one_per_parent": float(one), "one_comparison": float(single),
                           "all_pairs_capped": min(1.0, float(pairs)), "small_factor_odds": odds}
    require(forecasts[1024]["one_per_parent"] < 1.172e-5, "single estimate")
    require(forecasts[2048]["all_pairs_capped"] < 5.47e-13, "pair estimate")
    return {"year_updates_rounded_up": steps, "controls": small_controls(),
            "totient_checks": divisor_controls(), "archive": archive_controls(),
            "forecasts": forecasts}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
