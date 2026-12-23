"""Recompute the observed removal rate in the PrimeNet interval with deep P-1 work."""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import re

from rank_public_effort import MINIMUM, exponent_sieve

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=Path, help="directory containing effort-ranking.json and saved PrimeNet reports")
root = parser.parse_args().root
ranking = json.loads((root / "effort-ranking.json").read_bytes())
raw = gzip.decompress((root / ranking["input"]).read_bytes())
if sha256(raw).hexdigest() != ranking["report_sha256"]:
    raise ValueError("factor-effort report changed")
target = ranking["top"][0]
b1, b2 = target["b1"], target["b2"]
rows = list(csv.DictReader(raw.decode().splitlines()))
survivors = {int(row["Exponent"]) for row in rows if
             (int(row["TF"]), int(row["P-1 B1"] or 0), int(row["P-1 B2"] or 0)) == (81, b1, b2)}
lo, hi = min(survivors), max(survivors)
flags = exponent_sieve()
exponents = {p for p in range(lo, hi + 1) if flags[p - MINIMUM]}

# The second request repeats the last exponent of the first page, which
# could have multiple factors. Deduplicate (p, q) across that boundary.
factors = defaultdict(set)
pages = []
first = lo
while True:
    path = root / f"prime-factors-{first}-{hi}.gz"
    page = gzip.decompress(path.read_bytes())
    body = re.search(r"<pre [^>]+>(.*?)</pre>", page.decode(), re.S)[1]
    records = list(csv.DictReader(body.strip().splitlines()))
    for row in records:
        p = int(row["Exponent"])
        q = int(row["Factor"])
        if p not in exponents or q < 2 or q.bit_length() >= p or pow(2, p, q) != 1:
            raise ArithmeticError(f"invalid factor {q} for M{p}")
        factors[p].add(q)
    pages.append(dict(file=path.name, sha256=sha256(page).hexdigest(),
                      url=f"https://www.mersenne.org/report_factors/?exp_lo={first}&exp_hi={hi}&txt=1&dispdate=1"))
    if b"Query results limited" not in page:
        break
    last = int(records[-1]["Exponent"])
    if last <= first:
        raise ValueError("factor page failed to advance")
    first = last

if survivors & set(factors) or exponents != survivors | set(factors):
    raise ValueError("gap or overlap in public status coverage")
small = {p for p, qs in factors.items() if min(qs) < (1 << 81)}
large = sorted(set(factors) - small)

# Certify each remaining factor using only small arithmetic. For E =
# 2p*lcm(1,...,B1), divide k=(q-1)/(2p) by gcd(k,lcm(1,...,B1)).
# If the remainder is 1 or a single prime r<=B2, then q-1 divides E*r.
# Checking 3^(q-1) mod q directly avoids any assumption that q is prime.
sieve = bytearray([1]) * (b1 + 1)
for d in range(2, isqrt(b1) + 1):
    if sieve[d]:
        sieve[d*d::d] = bytes(len(range(d*d, b1+1, d)))
primes = [d for d in range(2, b1+1) if sieve[d]]
hits = []
for p in large:
    q = min(factors[p])
    rest, rem = divmod(q-1, 2*p)
    if rem or pow(3, q-1, q) != 1:
        raise ArithmeticError("order check failed")
    for d in primes:
        if d > rest:
            break
        power = d
        while power <= b1 and rest % d == 0:
            rest //= d
            power *= d
    if rest > b2 or any(rest % d == 0 for d in range(2, isqrt(rest) + 1)):
        raise ArithmeticError("factor outside P-1 bounds")
    hits.append(dict(p=p, q=str(q), extra_prime=rest))

rate = len(hits) / (len(hits) + len(survivors))
other = ranking["best_tf_only"]
crossing = 1 - (target["tf_bits"] - 1) / (other["tf_bits"] - 1) * (other["exponent"] / target["exponent"])**2
print(json.dumps(dict(lo=lo, hi=hi, b1=b1, b2=b2, prime_exponents=len(exponents),
                      verified_factors=sum(map(len, factors.values())), below_two_to_81=len(small),
                      extra_exclusions=len(hits), untested=len(survivors),
                      observed_fraction=rate, modeled_fraction=target["pm1_rejection"],
                      crossover_vs_deepest_tf=crossing,
                      relative_rate_using_observed=target["relative_chance_per_day"] *
                      (1 - target["pm1_rejection"]) / (1 - rate),
                      sources=pages, certificates=hits), indent=2))
